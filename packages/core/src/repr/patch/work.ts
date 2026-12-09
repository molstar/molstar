/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The ops at work (_spec/patches.md "Patches", All or nothing): a draft over the root, made of the nodes along the
// paths the ops touch, each draft knowing where it came from (the old root's node and its address, or made by the
// patch). Every op is checked whole before it changes anything, so a refused op leaves the draft as it was. `finalize`
// gives the new root by structural sharing: an untouched subtree is the old object. The draft records each op's
// inverse against the state just before it, and gives the net `Changes` (net-changes.ts).

import {
  type Address,
  type Column,
  IdHint,
  IdPattern,
  type Issue,
  isNode,
  isRecord,
  isReservedKey,
  issueOf,
  KindPattern,
  MaxDepth,
  type Node,
  OperatorKinds,
  nodesEqual,
  own,
  type Params,
  type Remark,
  resolveAddress,
  sameRevision,
  type TreePath,
  type Value,
} from '../tree/index.js';
import { childIndex } from '../tree/select.js';
import { isUnder, nodeHeight, setIn, valueHeight } from './paths.js';
import { type Op, type PatchCode, PatchIssues, type Place, type RemarkOp, type Where } from './patch.js';
import { nodeRemarkOps, remark } from './remark-ops.js';
import { type Held, type KeyRows, seal, setRows, wholeKey } from './rows.js';

/** A node of the draft. Its unchanged parts are read from `base`; `kids` is materialized on first use. */
export interface Draft {
  /** The node this draft reads its unchanged parts from. */
  base: Node;
  /** The old root's node this one descends from (kept through moves and a replace); none when made from nothing. */
  origin: Node | undefined;
  /** The origin's address in the old root. */
  oldAddress: Address | undefined;
  /** Inserted or replaced, or inside a node that was. */
  made: boolean;
  /** Moved to another parent or renamed by an op. */
  relocated: boolean;
  kind: string;
  id: string | undefined;
  params: Params | undefined;
  custom: Params | undefined;
  /** A data form's positional values (a ref rewrite or a remark op's path may change them; no other op does). */
  args: readonly Value[] | undefined;
  /** Its remarks (a `remark` op sets them; every other op keeps them). */
  remarks: readonly Remark[] | undefined;
  /** The paths into its values a `remark` op set the remarks at. */
  remarkPaths: TreePath[] | undefined;
  /** Keys changed by ops or ref rewrites, by where. */
  touched: { params?: Set<string>; custom?: Set<string> } | undefined;
  /** Keys an op set (not a ref rewrite, not an unset): what the patch wrote, as site keys (refs.ts `siteKey`). */
  written: Set<string> | undefined;
  /** Keys an op set or unset, as site keys. */
  byOp: Set<string> | undefined;
  kids: Draft[] | undefined;
  /** The kids by id (the first of two with one id), with `kids`. */
  byId: Map<string, Draft> | undefined;
  /** How many kids have no id, with `kids`. */
  anonymous: number;
  parent: Draft | undefined;
  /**
   * Lineage (_spec/patches.md "Patches", One form per parent): the draft whose children it was when they were first
   * read, and its index there; none when an op made it. A child with no id is known by them, never by its node object
   * (one object may sit at two indices) nor by where it is now.
   */
  home: Draft | undefined;
  homeIndex: number;
  /**
   * The kids as first read, by their index then: a child's old index finds it wherever it is now. Copied before the
   * first op changes `kids` (`changeKids`); until then `kids` is it.
   */
  firstKids: Draft[] | undefined;
  /** Taken out by a remove or a replace. */
  detached: boolean;
  /** The columns a `set-rows` copied into its values, which later ones write in place, and where (rows.ts). */
  columns: Map<Column, Held> | undefined;
  /** The rows `set-rows` wrote, by site key (rows.ts `KeyRows`): what `Changes` says of a key they alone changed. */
  columnRows: Map<string, KeyRows> | undefined;
}

function draftOf(
  node: Node,
  origin: Node | undefined,
  oldAddress: Address | undefined,
  made: boolean,
  parent: Draft | undefined,
): Draft {
  return {
    base: node,
    origin,
    oldAddress,
    made,
    relocated: false,
    kind: node.kind,
    id: node.id,
    params: node.params,
    custom: node.custom,
    args: node.args,
    remarks: node.remarks,
    remarkPaths: undefined,
    touched: undefined,
    written: undefined,
    byOp: undefined,
    kids: undefined,
    byId: undefined,
    anonymous: 0,
    parent,
    home: undefined,
    homeIndex: -1,
    firstKids: undefined,
    detached: false,
    columns: undefined,
    columnRows: undefined,
  };
}

/** A parent's index of its kids by id, built again (the first of two with one id wins). */
function reindex(p: Draft) {
  const byId = new Map<string, Draft>();
  let anonymous = 0;
  for (const k of p.kids!) {
    if (k.id === undefined) anonymous++;
    else if (!byId.has(k.id)) byId.set(k.id, k);
    else Twins.add(p);
  }
  p.byId = byId;
  p.anonymous = anonymous;
}

/** A kid out of its parent's index; a sibling with the same id (a malformed tree) takes its place. */
function unindex(p: Draft, d: Draft) {
  if (d.id === undefined || p.byId!.get(d.id) !== d) return;
  p.byId!.delete(d.id);
  if (!Twins.has(p)) return;
  const twin = p.kids!.find((k) => k.id === d.id);
  if (twin) p.byId!.set(d.id, twin);
}

/** Parents that had two kids with one id when materialized (a malformed tree): only they look for a twin. */
const Twins = new WeakSet<Draft>();

/** Normalization of what a patch makes, when a language is given (Applying, step 3). */
export interface Normalizer {
  node(node: Node): Node;
  value(kind: string, key: string, value: Value): Value;
  /** A `set-rows`'s values, typed by the column declared at `path` inside the param's value; undefined: none is. */
  column(kind: string, key: string, path: readonly (string | number)[], value: Value): Value | undefined;
}

const isAddress = (a: unknown): a is Address => Array.isArray(a) && a.every((s) => typeof s === 'string');
const isPlace = (p: unknown): p is Place =>
  isRecord(p as Value) &&
  ((Object.hasOwn(p as object, 'after') &&
    ((p as { after: unknown }).after === null || typeof (p as { after: unknown }).after === 'string')) ||
    (p as { last?: unknown }).last === true);
const isWhere = (w: unknown) => w === undefined || w === 'params' || w === 'custom';
/** An operator node as a data form: no id, no children (_spec/README.md "The tree", Operator kinds). */
const operatorForm = (n: Node) => OperatorKinds.has(n.kind) && n.id === undefined && !n.children;
/** An index among children: an integer from 0. */
const isIndex = (v: unknown): v is number => Number.isSafeInteger(v) && (v as number) >= 0;

class Refused {
  constructor(readonly issue: Issue) {}
}

/**
 * A key of a node as one string: a param's own key, a custom key marked apart (`custom` NUL key), an arg's index
 * (`args` NUL index). What an op writes and a ref rewrite changes; refs.ts reads it back (`keyOfSite`).
 */
export const siteKeyOf = (where: Where | 'args', key: string | number): string =>
  where === 'params' ? String(key) : `${where}\u0000${key}`;

/** What the ref index hears of the ops, so it is derived across them (ref-index.ts, `LiveRefs`). */
export interface WorkListener {
  /** An op set or unset a key of a draft (a site key: params, or custom marked apart). */
  key(d: Draft, key: string): void;
  /** A draft was made (inserted, or a replacement of `old`). */
  made(d: Draft, old?: Draft): void;
}

/** What an inverse op restores, for the inverse's restoring sets (apply.ts); `key` a site key. */
export type InverseMeta =
  | { readonly kind: 'key'; readonly draft: Draft; readonly key: string }
  | { readonly kind: 'node'; readonly draft: Draft }
  | { readonly kind: 'move'; readonly from: Address; readonly to: Address }
  | undefined;

/** The draft of a root and the ops applied to it so far. */
export class Work {
  readonly root: { draft: Draft };
  /** Each applied op's inverse, in the order applied (the patch's inverse is them reversed), and what it restores. */
  readonly inverse: Op[] = [];
  readonly inverseMeta: InverseMeta[] = [];
  /** Address changes, in order: what refs follow. */
  readonly moves: { readonly from: Address; readonly to: Address }[] = [];
  /** Subtrees taken out (removed, or a replaced node's kids): where `removed` is read from. */
  readonly gone: { draft: Draft; cover: Address | undefined }[] = [];
  /** Whether an op inserted, removed, replaced, renamed or moved a node to another parent. */
  structural = false;
  listener?: WorkListener;
  private index = 0;

  constructor(
    readonly old: Node,
    readonly normalizer?: Normalizer,
    /** A node's height, exact up to the budget (`nodeHeight`; a caller holding shared subtrees gives one by object). */
    readonly height: (node: Node, budget: number) => number = nodeHeight,
  ) {
    this.root = { draft: draftOf(old, old, [], false, undefined) };
  }

  refuse(code: PatchCode, message: string, ...at: (string | number)[]): never {
    throw new Refused(
      issueOf(PatchIssues, code, message, {
        // the patch tree's path, as patchToNode lays the op out: its kind, or its params by name
        path: ['children', this.index, ...(at[0] === 'kind' ? ['kind'] : at.length ? ['params', ...at] : [])],
        hint: PatchIssues.codes[code].hint,
      }),
    );
  }

  /** A draft's kids, materialized on first use with their index by id (the first of two with one id). */
  kids(d: Draft): Draft[] {
    if (d.kids) return d.kids;
    const children = d.base.children ?? [];
    d.kids = children.map((c, i) => {
      // the old root's children are the origin's own: a made node's (a replacement's too) are new
      const inner = d.base === d.origin ? c : undefined;
      const oldAddress = inner && d.oldAddress && c.id !== undefined ? [...d.oldAddress, c.id] : undefined;
      const k = draftOf(c, inner, oldAddress, d.made, d);
      k.home = d;
      k.homeIndex = i;
      return k;
    });
    reindex(d);
    return d.kids;
  }

  /** `kids` about to change: the order as first read kept for lineage (copied once, only for a parent an op changes). */
  private changeKids(d: Draft): Draft[] {
    d.firstKids ??= d.kids!.slice();
    return d.kids!;
  }

  /** The draft `tail` (child indices as first read) below `d`, by lineage: wherever each is now. */
  belowFirst(d: Draft, tail: readonly number[]): Draft | undefined {
    let at: Draft | undefined = d;
    for (const i of tail) {
      const kids: Draft[] = this.kids(at);
      at = (at.firstKids ?? kids)[i];
      if (!at) return undefined;
    }
    return at;
  }

  /**
   * A draft's node in the old root by lineage: its origin, or, inside a replacement, the replaced node's child at the
   * same index as first read; none for a node an op inserted (or inside one): it has no old self.
   */
  oldSelf(d: Draft): Node | undefined {
    if (d.origin) return d.origin;
    return d.home ? this.oldSelf(d.home)?.children?.[d.homeIndex] : undefined;
  }

  /** The nearest draft by lineage (itself, or its homes up) with an address in the old root. */
  oldOwner(d: Draft): Draft | undefined {
    let at: Draft | undefined = d;
    while (at && !at.oldAddress) at = at.home;
    return at;
  }

  /** The kid with `id`: O(1) once its parent is materialized (the child index of the base's array before). */
  kid(d: Draft, id: string): Draft | undefined {
    if (!d.kids) {
      const i = childIndex(d.base.children, id);
      return i < 0 ? undefined : this.kids(d)[i];
    }
    return d.byId!.get(id);
  }

  /** The draft at an address (materialized along the path), or undefined. */
  find(address: Address): Draft | undefined {
    let d: Draft | undefined = this.root.draft;
    for (const id of address) {
      d = this.kid(d, id);
      if (!d) return undefined;
    }
    return d;
  }

  /** The draft `tail` (child positions) below `d`, materialized; undefined past the end. */
  below(d: Draft, tail: readonly number[]): Draft | undefined {
    let at: Draft | undefined = d;
    for (const i of tail) {
      at = this.kids(at)[i];
      if (!at) return undefined;
    }
    return at;
  }

  /** Whether a draft is in the tree now (no ancestor taken out). */
  attached(d: Draft): boolean {
    let at: Draft | undefined = d;
    while (at.parent) {
      if (at.detached) return false;
      at = at.parent;
    }
    return !at.detached && at === this.root.draft;
  }

  /** A draft's address now, or undefined (out of the tree, or under a node without an id). */
  addressOf(d: Draft): Address | undefined {
    const ids: string[] = [];
    let at: Draft | undefined = d;
    while (at.parent) {
      if (at.detached || at.id === undefined) return undefined;
      ids.push(at.id);
      at = at.parent;
    }
    return at === this.root.draft && !at.detached ? ids.reverse() : undefined;
  }

  /**
   * The old root's address of the node now at `address`, or undefined when a node made by the patch is there (or
   * none): whether an address still names the node it named (link integrity, a ref's target's identity).
   */
  originAt(address: Address): Address | undefined {
    // a replacement is an edit in place: below it, a node at an id the old node had is that node; an inserted node
    // is none of the old root's
    let d: Draft | undefined = this.root.draft;
    let old: Address | undefined = d.oldAddress;
    let i = 0;
    for (; i < address.length && d.kids; i++) {
      const parent: Draft = d;
      d = d.byId!.get(address[i]);
      if (!d) return undefined;
      if (d.oldAddress) old = d.oldAddress;
      else if (d.made && !parent.made) old = undefined;
      else old = old && [...old, address[i]];
    }
    if (old && i < address.length) old = [...old, ...address.slice(i)];
    return old && resolveAddress(this.old, old) ? old : undefined;
  }

  /** Applies op number `index`, or returns why it is refused (nothing changed then). */
  apply(op: Op, index: number): Issue | undefined {
    this.index = index;
    try {
      this.op(op);
      return undefined;
    } catch (e) {
      if (e instanceof Refused) return e.issue;
      throw e;
    }
  }

  private op(op: Op) {
    if (!op || typeof op !== 'object') this.refuse('repr.patch.op', 'An op is an object with `op`');
    switch (op.op) {
      case 'set':
        return this.set(op.at, op.key, op.value, op.where);
      case 'unset':
        return this.unset(op.at, op.key, op.where);
      case 'insert':
        return this.insert(op.parent, op.place, op.node);
      case 'remove':
        return this.remove(op.at, op.child);
      case 'move':
        return this.move(op.at, op.child, op.parent, op.place, op.rename);
      case 'replace':
        return this.replace(op.at, op.node);
      case 'remark':
        return remark(this, op);
      case 'set-rows':
        return setRows(this, op);
      default:
        this.refuse(
          'repr.patch.op',
          'Not an op: set, unset, insert, remove, move, replace, remark or set-rows',
          'kind',
        );
    }
  }

  target(at: unknown, key = 'at'): Draft {
    if (!isAddress(at)) this.refuse('repr.patch.op', 'An address is a list of ids', key);
    const d = this.find(at);
    if (!d) this.refuse('repr.patch.target', 'No node at this address', key);
    return d;
  }

  keyOf(key: unknown, where: unknown) {
    if (typeof key !== 'string') this.refuse('repr.patch.op', 'A key is a string', 'key');
    if (!isWhere(where)) this.refuse('repr.patch.op', '`where` is params or custom', 'where');
    if (isReservedKey(key)) this.refuse('repr.patch.key', 'A reserved key', 'key');
  }

  touch(d: Draft, where: Where, key: string, op: 'set' | 'unset' | 'rewrite' | 'rows') {
    d.touched ??= {};
    (d.touched[where] ??= new Set()).add(key);
    if (op === 'rows') return;
    const site = siteKeyOf(where, key);
    wholeKey(d, site);
    if (op === 'rewrite') return;
    (d.byOp ??= new Set()).add(site);
    if (op === 'set') (d.written ??= new Set()).add(site);
    else d.written?.delete(site);
    this.listener?.key(d, site);
  }

  private set(at: Address, key: string, value: Value, where: Where = 'params') {
    this.keyOf(key, where);
    const d = this.target(at);
    if (value === undefined) this.refuse('repr.patch.op', 'A set has a value', 'value');
    if (at.length + 2 + valueHeight(value, MaxDepth) > MaxDepth)
      this.refuse('repr.patch.depth', `The value nests past ${MaxDepth} levels`, 'value');
    const v = where === 'params' && this.normalizer ? this.normalizer.value(d.kind, key, value) : value;
    seal(d, where, key); // compared and kept whole: a set-rows copy is the tree's from here
    const record = d[where];
    const old = record ? own(record, key) : undefined;
    if (old !== undefined && sameRevision(old, v)) return; // a no-op keeps the node (equal remarks too)
    this.push(old === undefined ? { op: 'unset', at, key, where } : { op: 'set', at, key, value: old, where }, {
      kind: 'key',
      draft: d,
      key: siteKeyOf(where, key),
    });
    d[where] = { ...record, [key]: v };
    this.touch(d, where, key, 'set');
  }

  private unset(at: Address, key: string, where: Where = 'params') {
    this.keyOf(key, where);
    const d = this.target(at);
    seal(d, where, key);
    const record = d[where];
    const old = record ? own(record, key) : undefined;
    if (old === undefined) return;
    this.push({ op: 'set', at, key, value: old, where }, { kind: 'key', draft: d, key: siteKeyOf(where, key) });
    const next = { ...record };
    delete next[key];
    d[where] = Object.keys(next).length ? next : undefined;
    this.touch(d, where, key, 'unset');
  }

  push(op: Op, meta: InverseMeta) {
    this.inverse.push(op);
    this.inverseMeta.push(meta);
  }

  /**
   * A place checked whole: one of after (a sibling's id, or null for first), last and index (an integer from 0); an
   * index beside another is no place. Whether it is by index.
   */
  private placeOf(place: unknown): boolean {
    if (!isRecord(place as Value)) this.refuse('repr.patch.op', 'A place is {after}, {last: true} or {index}');
    const p = place as { after?: unknown; last?: unknown; index?: unknown };
    if (Object.hasOwn(p, 'index')) {
      if (Object.hasOwn(p, 'after') || Object.hasOwn(p, 'last'))
        this.refuse('repr.patch.op', 'An index is the place alone', 'index');
      if (!isIndex(p.index)) this.refuse('repr.patch.op', 'An index is an integer from 0', 'index');
      return true;
    }
    if (!isPlace(place)) this.refuse('repr.patch.op', 'A place is {after}, {last: true} or {index}');
    return false;
  }

  /** Where `place` puts a node among a parent's kids, `skip` (a moved node) out of them; refuses a place naming none. */
  private position(p: Draft, place: Place, skip?: Draft): number {
    const kids = p.kids!;
    const out = skip && skip.parent === p ? 1 : 0;
    if ('index' in place) {
      // the node moved not counted, as an `after` place does not count it
      if (place.index > kids.length - out)
        this.refuse('repr.patch.place', "The index is past the parent's children", 'index');
      return place.index;
    }
    if ('last' in place && place.last === true) return kids.length - out;
    const after = (place as { after: string | null }).after;
    if (after === null) return 0;
    const k = p.byId!.get(after);
    if (!k || k === skip) this.refuse('repr.patch.place', 'The place names no sibling', 'after');
    const i = kids.indexOf(k);
    return out && kids.indexOf(skip!) < i ? i : i + 1;
  }

  /**
   * One form per parent, read before each op (_spec/patches.md "Patches", One form per parent): a place or a target by
   * id under a parent holding a child with no id names nothing there; an index and `child` are read under any parent.
   */
  private addressable(d: Draft, key: string) {
    this.kids(d);
    if (d.anonymous) this.refuse('repr.patch.unaddressable', 'A child of this parent has no id', key);
  }

  /** The child at `child` of the parent at `at`, read whole: the parent and the child's index. */
  private childAt(at: unknown, child: unknown): { p: Draft; i: number } {
    if (!isIndex(child)) this.refuse('repr.patch.op', 'A child is an index from 0', 'child');
    const p = this.target(at);
    if (child >= this.kids(p).length) this.refuse('repr.patch.target', 'No child at this index', 'child');
    return { p, i: child };
  }

  /** A node an op embeds: of a word kind; by index, an operator form too (no id, no children: a data form). */
  private checkNode(node: unknown, key: string, byIndex = false): asserts node is Node {
    if (!isNode(node) || !(KindPattern.test(node.kind) || (byIndex && operatorForm(node))))
      this.refuse('repr.patch.op', 'Not a node', key);
  }

  private insert(parent: Address, place: Place, node: Node) {
    const p = this.target(parent, 'parent');
    const byIndex = this.placeOf(place);
    this.checkNode(node, 'node', byIndex);
    if (byIndex) this.kids(p);
    else this.addressable(p, 'parent');
    // by index, a node with no id too (_spec/patches.md "Patches", The index place and `child`)
    if (node.id !== undefined || !byIndex) {
      if (node.id === undefined || !IdPattern.test(node.id))
        this.refuse('repr.patch.id', `An inserted node has an id: ${IdHint}`, 'node');
      if (p.byId!.has(node.id)) this.refuse('repr.patch.id', 'A sibling has this id', 'node');
    }
    const i = this.position(p, place);
    if (parent.length + 1 + this.height(node, MaxDepth) > MaxDepth)
      this.refuse('repr.patch.depth', `The node would sit past ${MaxDepth} levels`, 'node');
    const n = this.normalizer ? this.normalizer.node(node) : node;
    const d = draftOf(n, undefined, undefined, true, p);
    this.changeKids(p).splice(i, 0, d);
    if (node.id !== undefined) p.byId!.set(node.id, d);
    else p.anonymous++;
    // an index op's inverse is by index: it names one child on the exact revision
    this.push(
      byIndex ? { op: 'remove', at: parent, child: i } : { op: 'remove', at: [...parent, node.id!] },
      undefined,
    );
    this.structural = true;
    this.listener?.made(d);
  }

  private remove(at: Address, child: number | undefined) {
    if (!isAddress(at)) this.refuse('repr.patch.op', 'An address is a list of ids', 'at');
    let p: Draft;
    let d: Draft;
    if (child !== undefined) {
      const c = this.childAt(at, child);
      p = c.p;
      d = p.kids![c.i];
    } else {
      if (!at.length) this.refuse('repr.patch.op', 'The root is never removed', 'at');
      p = this.target(at.slice(0, -1));
      const k = this.kid(p, at[at.length - 1]);
      if (!k) this.refuse('repr.patch.target', 'No node at this address', 'at');
      d = k;
      this.addressable(p, 'at');
    }
    const kids = p.kids!;
    const i = kids.indexOf(d);
    const parent = child !== undefined ? at : at.slice(0, -1);
    this.push(
      {
        op: 'insert',
        parent,
        place: child !== undefined ? { index: i } : { after: i > 0 ? kids[i - 1].id! : null },
        node: this.finalize(d),
      },
      { kind: 'node', draft: d },
    );
    this.changeKids(p).splice(i, 1);
    if (d.id !== undefined) unindex(p, d);
    else p.anonymous--;
    d.detached = true;
    this.gone.push({ draft: d, cover: undefined });
    this.structural = true;
  }

  private move(at: Address, child: number | undefined, parent: Address, place: Place, rename: string | undefined) {
    if (!isAddress(at)) this.refuse('repr.patch.op', 'An address is a list of ids', 'at');
    if (child === undefined && !at.length) this.refuse('repr.patch.op', 'The root is never moved', 'at');
    const byIndex = this.placeOf(place);
    if (rename !== undefined && (typeof rename !== 'string' || !IdPattern.test(rename)))
      this.refuse('repr.patch.id', `A new id is an id: ${IdHint}`, 'rename');
    let src: Draft;
    let d: Draft;
    /** The parent's address, and the node's (none for a node with no id). */
    let from: Address;
    let nodeAt: Address | undefined;
    if (child !== undefined) {
      const c = this.childAt(at, child);
      src = c.p;
      d = src.kids![c.i];
      from = at;
      nodeAt = d.id !== undefined ? [...at, d.id] : undefined;
      // no op takes an id away, so no inverse could give one back
      if (d.id === undefined && rename !== undefined)
        this.refuse('repr.patch.id', 'A node with no id takes no new id', 'rename');
    } else {
      from = at.slice(0, -1);
      src = this.target(from);
      const k = this.kid(src, at[at.length - 1]);
      if (!k) this.refuse('repr.patch.target', 'No node at this address', 'at');
      d = k;
      nodeAt = at;
    }
    const dst = this.target(parent, 'parent');
    if (nodeAt && isUnder(parent, nodeAt)) this.refuse('repr.patch.cycle', 'A node never moves under itself', 'parent');
    if (child === undefined) this.addressable(src, 'at');
    if (byIndex) this.kids(dst);
    else this.addressable(dst, 'parent');
    // a node with no id takes an index place wherever it goes, as its insert does
    if (d.id === undefined && !byIndex) this.refuse('repr.patch.id', 'A node with no id takes an index place', 'place');
    const id = rename ?? d.id;
    const taken = id !== undefined ? dst.byId!.get(id) : undefined;
    if (taken && taken !== d) this.refuse('repr.patch.id', 'A sibling has this id', 'rename');
    const j = this.position(dst, place, d);
    const sameParent = src === dst;
    if (
      !sameParent &&
      parent.length > from.length &&
      parent.length + 1 + this.height(this.finalize(d, false), MaxDepth) > MaxDepth
    )
      this.refuse('repr.patch.depth', `The node would sit past ${MaxDepth} levels`, 'parent');
    const srcKids = src.kids!;
    const i = srcKids.indexOf(d);
    if (sameParent && id === d.id && i === j) return; // where it is: a no-op
    const to = id !== undefined ? [...parent, id] : undefined;
    // a node with an address moved to another parent or renamed: refs follow it
    const relocates = !sameParent || id !== d.id;
    const changes = !!nodeAt && !!to && relocates;
    // each part of the inverse in its forward part's form: by index where the op read one, or the node has no id
    const backAt = byIndex || id === undefined ? { at: parent, child: j } : { at: to! };
    const backPlace = child !== undefined ? { index: i } : { after: i > 0 ? srcKids[i - 1].id! : null };
    this.push(
      { op: 'move', ...backAt, parent: from, place: backPlace, ...(id !== d.id ? { rename: d.id! } : {}) },
      changes ? { kind: 'move', from: to!, to: nodeAt! } : undefined,
    );
    this.changeKids(src).splice(i, 1);
    if (d.id !== undefined) unindex(src, d);
    else src.anonymous--;
    this.changeKids(dst).splice(j, 0, d);
    d.id = id;
    d.parent = dst;
    if (id !== undefined) dst.byId!.set(id, d);
    else dst.anonymous++;
    if (relocates) this.structural = true;
    if (changes) {
      d.relocated = true;
      this.moves.push({ from: nodeAt!, to: to! });
    }
  }

  private replace(at: Address, node: Node) {
    const d = this.target(at);
    this.checkNode(node, 'node');
    if (node.id !== d.id) this.refuse('repr.patch.id', 'A replacement keeps the id of what it replaces', 'node');
    if (at.length + this.height(node, MaxDepth) > MaxDepth)
      this.refuse('repr.patch.depth', `The node would sit past ${MaxDepth} levels`, 'node');
    const n = this.normalizer ? this.normalizer.node(node) : node;
    const old = this.finalize(d);
    if (sameRevision(n, old)) return; // equal by both hashes: keeps the old object
    if (nodesEqual(n, old)) {
      // other in remarks only: the node stays itself, its remarks (and those below it) set by remark ops
      const ops: RemarkOp[] = [];
      nodeRemarkOps(old, n, at, [], ops);
      for (const op of ops) remark(this, op);
      return;
    }
    this.push({ op: 'replace', at, node: old }, { kind: 'node', draft: d });
    const next = draftOf(n, d.origin, d.oldAddress, true, d.parent);
    next.relocated = d.relocated;
    // a replacement is an edit in place: its lineage is the replaced node's
    next.home = d.home;
    next.homeIndex = d.homeIndex;
    // what the old node held is made over at its address; a node moved into it from elsewhere is gone
    if (d.kids) for (const k of d.kids) this.gone.push({ draft: k, cover: d.oldAddress });
    d.detached = true;
    if (!d.parent) this.root.draft = next;
    else {
      const kids = this.changeKids(d.parent);
      kids[kids.indexOf(d)] = next;
      if (d.id !== undefined && d.parent.byId!.get(d.id) === d) d.parent.byId!.set(d.id, next);
    }
    this.structural = true;
    this.listener?.made(next, d);
  }

  /**
   * Sets a value at `rel` in a draft (a ref rewritten): `['params', key, …]`, `['custom', key, …]` or `['args', i,
   * …]`, at any depth. Not written by an op; true when it changed the draft.
   */
  rewrite(d: Draft, rel: TreePath, value: Value): boolean {
    const [where, key] = rel;
    if (where === 'args') {
      const old = typeof key === 'number' ? d.args?.[key] : undefined;
      if (old === undefined) return false;
      const next = setIn(old, rel.slice(2), value);
      if (next === old) return false;
      const args = [...d.args!];
      args[key as number] = next;
      d.args = args;
      return true;
    }
    if ((where !== 'params' && where !== 'custom') || typeof key !== 'string') return false;
    const record = d[where];
    const old = record ? own(record, key) : undefined;
    if (old === undefined) return false;
    const next = setIn(old, rel.slice(2), value);
    if (next === old) return false;
    d[where] = { ...record, [key]: next };
    this.touch(d, where, key, 'rewrite');
    return true;
  }

  /** The node a draft stands for now; with `sealing`, its `set-rows` copies (and those below) are its own (rows.ts `seal`). */
  finalize(d: Draft = this.root.draft, sealing = true): Node {
    if (sealing) seal(d);
    const base = d.base;
    let children = base.children;
    if (d.kids) {
      const out = d.kids.map((k) => this.finalize(k, sealing));
      const same =
        !!base.children && out.length === base.children.length && out.every((c, i) => c === base.children![i]);
      children = same ? base.children : out;
    }
    if (
      children === base.children &&
      d.kind === base.kind &&
      d.id === base.id &&
      d.params === base.params &&
      d.custom === base.custom &&
      d.args === base.args &&
      d.remarks === base.remarks
    )
      return base;
    const n: { -readonly [K in keyof Node]: Node[K] } = { kind: d.kind };
    if (d.id !== undefined) n.id = d.id;
    if (d.params !== undefined) n.params = d.params;
    if (d.custom !== undefined) n.custom = d.custom;
    // a list the ops emptied is dropped, never left `[]` (_spec/patches.md "Patches", No empty list); one the node had is kept
    if (children !== undefined && (children.length || children === base.children)) n.children = children;
    if (d.args !== undefined) n.args = d.args;
    if (d.remarks !== undefined) n.remarks = d.remarks;
    return n;
  }
}
