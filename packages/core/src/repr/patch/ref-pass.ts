/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The core's pass over refs (_spec/patches.md "Patches", Refs follow a move or a rename): a ref is an address atom
// anywhere (params, custom data, `any`, lists, records, data forms' args, tables), with or without a language; and,
// with a language, an address string in a value it types `ref` (not those with `in`), in params only, inside lists,
// records, maps, unions (by the member validation would choose), tables, data forms' args and slots. A string anywhere
// else is never a ref. A stored patch's slot is walked by its own rule: its `at` and `parent`, the refs in the nodes it
// embeds by the target language, and a `set` value whose key the target language types as a ref in any kind that has it
// (by the language alone, never by reading the spec), each resolved over a dry run of the step's earlier ops; a
// relative ref in an op's value from the node the op writes (its target, or the embedded node and its descendants by
// their ids). A use's overrides (`<language id>.override`) are walked as a stored patch's values and nodes, a relative
// ref there from the node the op writes inside the instance (the use's address, then the op's ids: an address through
// the use); their `at` and `parent` are no refs here (def-refs.ts reads them). With definitions, a ref past a use names
// through its def's skeleton, and an address a def resolver answers names a node (_spec/patches.md "Patches", Link
// integrity).

import { type Fields, type KindSpec, type Language, type ParamType, type ValidateOptions } from '../schema/index.js';
import {
  type Address,
  isAddressAtom,
  isColumn,
  isNode,
  isRecord,
  type Node,
  own,
  printAddress,
  resolveAddress,
  type TreePath,
  type Value,
} from '../tree/index.js';
import { slotLanguage } from '../schema/ops.js';
import { Skeletons } from '../schema/skeleton.js';
import { firstUse, traceIds } from '../schema/trace.js';
import { unionMember } from '../schema/validate.js';
import { isAtomObject } from '../tree/values.js';
import { patchFromNode, patchTarget } from './language.js';
import type { Op, Where } from './patch.js';
import { heldRecords, holderOf, type RecordPlace, type RefValue, relativeOf } from './refs.js';
import { Work } from './work.js';

/** Where a stored patch's ref resolves: the spec with the step's ops before `op` applied (or through it, `after`). */
export interface Step {
  /** The stored patch's node. */
  readonly slot: Node;
  /** Where the stored patch is in the node that holds it. */
  readonly rel: TreePath;
  readonly op: number;
  readonly after: boolean;
  /** A stored patch inside another's embedded node or `set` value: that op's step, its dry run's starting state. */
  readonly outer?: Step;
  /**
   * For a relative ref in the op's own content: the address of the node the op writes, its holder in the dry run (the
   * target of a `set`, an embedded node or its descendant); absent where none has one.
   */
  readonly holder?: Address;
  /** A use's override: no dry run, its refs name in the tree, through the use. */
  readonly override?: true;
}

/** Whether values of a type may hold a ref or a slot (memoized per type object). */
const Holds = new WeakMap<object, boolean>();
function holds(t: ParamType): boolean {
  let h = Holds.get(t);
  if (h !== undefined) return h;
  switch (t.type) {
    case 'ref':
      h = t.in === undefined;
      break;
    case 'node':
      h = true;
      break;
    case 'list':
    case 'map':
      h = holds(t.of);
      break;
    case 'record':
      h = Object.values(t.fields).some(holds);
      break;
    case 'table':
      h = Object.values(t.columns).some(holds);
      break;
    case 'union':
      h = t.of.some(holds);
      break;
    default:
      h = false;
  }
  Holds.set(t, h);
  return h;
}

/**
 * Whether a value of a type may hold an address atom in a valid tree (memoized per type object): a plain ref, `any`, a
 * slot, a table (its undeclared columns), and lists, maps, records and unions of them. A value of another type
 * (`list<number>`, a record of strings) is not walked: an atom there is refused by validation, never a ref.
 */
const MayHoldAtom = new WeakMap<object, boolean>();
function mayHoldAtom(t: ParamType): boolean {
  let h = MayHoldAtom.get(t);
  if (h !== undefined) return h;
  MayHoldAtom.set(t, true); // a recursive type: assumed to, while its parts are read
  switch (t.type) {
    case 'ref':
      h = t.in === undefined;
      break;
    case 'any':
    case 'node':
    case 'table':
      h = true;
      break;
    case 'list':
    case 'map':
      h = mayHoldAtom(t.of);
      break;
    case 'record':
      h = Object.values(t.fields).some(mayHoldAtom);
      break;
    case 'union':
      h = t.of.some(mayHoldAtom);
      break;
    default:
      h = false;
  }
  MayHoldAtom.set(t, h);
  return h;
}

export type Emit = (rel: TreePath, value: RefValue, step?: Step) => void;

/**
 * The types a language gives a params key across its kinds, those that may hold a ref or a slot (memoized per language
 * object): a stored `set` value is typed by them, without reading the spec (_spec/patches.md "Patches", a stored
 * patch).
 */
const KeyTypes = new WeakMap<Language, Map<string, readonly ParamType[]>>();
function keyTypes(language: Language, key: string): readonly ParamType[] {
  let byKey = KeyTypes.get(language);
  if (!byKey) {
    byKey = new Map();
    for (const kind of Object.keys(language.kinds)) {
      const params = own(language.kinds, kind)?.params;
      if (!params) continue;
      for (const k of Object.keys(params)) {
        const t = own(params, k);
        if (!t || !holds(t)) continue;
        const list = byKey.get(k) as ParamType[] | undefined;
        if (!list) byKey.set(k, [t]);
        else if (!list.includes(t)) list.push(t);
      }
    }
    KeyTypes.set(language, byKey);
  }
  return byKey.get(key) ?? [];
}

/**
 * The pass over one root: its sites, and the dry runs of its stored patches. Without a language it finds the address
 * atoms alone (a stored patch is then plain values: its atoms resolve in the root).
 */
export class RefPass {
  private readonly resolve: (id: string) => Language | undefined;
  /** The dry runs, by stored patch node and the root it starts from. */
  private readonly dry = new Map<Node, Map<Node, Node[]>>();
  private rootNode?: Node;
  /** While walking an op's embedded node or `set` value: that op's step, the outer step of a stored patch inside. */
  private outer?: Step;
  /** The address of the node being walked (when the walk was given one): a use's overrides' holders start there. */
  private at?: Address;
  /** The skeletons a root's refs through uses are read by. */
  private readonly skeletons = new WeakMap<Node, Skeletons>();

  constructor(
    root: Node | (() => Node),
    readonly language: Language | undefined,
    readonly options: ValidateOptions = {},
  ) {
    if (typeof root === 'function') this.rootOf = root;
    else this.rootNode = root;
    this.resolve = (id) => slotLanguage(id, language, options.languages);
  }

  private rootOf?: () => Node;
  get root(): Node {
    return (this.rootNode ??= this.rootOf!());
  }

  /**
   * The refs of a node of the tree: its params by its kind, its custom data, its data form's args (`rel` from it); `at`
   * its address, where it has one.
   */
  walkNode(n: Node, emit: Emit, at?: Address) {
    // no closure a node: the index's build walks every node of a tree
    const outer = this.at;
    this.at = at;
    try {
      this.node(this.language, n, [], emit);
    } finally {
      this.at = outer;
    }
  }

  /** The refs of one key of a node of kind `kind`: a param by its type, custom data and an untyped param by atoms. */
  walkKey(kind: string, key: string, v: Value, emit: Emit, where: Where = 'params', at?: Address) {
    const path = [where, key];
    const spec: KindSpec | undefined = where === 'params' && this.language ? own(this.language.kinds, kind) : undefined;
    const t = spec?.params ? own(spec.params, key) : undefined;
    this.within(at, () => {
      if (t) this.value(t, v, path, emit);
      else this.untyped(v, path, emit);
    });
  }

  private within(at: Address | undefined, f: () => void) {
    const outer = this.at;
    this.at = at;
    try {
      f();
    } finally {
      this.at = outer;
    }
  }

  /** The refs of one positional value of a data form of kind `kind`. */
  walkArg(kind: string, i: number, v: Value, emit: Emit) {
    const specs = this.language ? own(this.language.kinds, kind)?.data?.args : undefined;
    if (specs?.length) this.value(specs[Math.min(i, specs.length - 1)], v, ['args', i], emit);
    else this.untyped(v, ['args', i], emit);
  }

  /** The refs of a subtree of the tree's nodes, each with its node's child positions below the subtree's root. */
  walkSubtree(
    n: Node,
    emit: (tail: readonly number[], rel: TreePath, value: RefValue, step?: Step) => void,
    at?: Address,
  ) {
    const go = (x: Node, tail: number[], a: Address | undefined) => {
      this.walkNode(x, (rel, v, step) => emit(tail, rel, v, step), a);
      x.children?.forEach((c, i) => go(c, [...tail, i], a && c.id !== undefined ? [...a, c.id] : undefined));
    };
    go(n, [], at);
  }

  /**
   * Whether a ref's run names a node: in the root, or over its stored patch's dry run; with definitions, past a use
   * on its instance's surface; or an address the def resolver answers.
   */
  names(run: Address, step?: Step): boolean {
    const root = step && !step.override ? this.stateOf(step) : this.root;
    if (!root) return false;
    return resolveAddress(root, run) !== undefined || this.beyond(root, run);
  }

  /** A run no written node is at: a node of a use's instance on its surface, or an address the resolver answers. */
  private beyond(root: Node, run: Address): boolean {
    const d = this.language?.definitions;
    if (!d) return false; // a def resolver answers for definitions only
    if (firstUse(d, root, run) >= 0) {
      let sk = this.skeletons.get(root);
      if (!sk) this.skeletons.set(root, (sk = new Skeletons(this.language!, d, root, this.options.resolve)));
      return traceIds(sk, root, run).kind === 'instance';
    }
    return !!this.options.resolve?.(run);
  }

  /** The spec a stored patch's ref resolves over: its dry run at the op, started from its outer step's state. */
  private stateOf(step: Step): Node | undefined {
    const from = step.outer ? this.stateOf(step.outer) : this.root;
    const states = from && this.states(step.slot, from);
    return states && states[Math.min(step.op + (step.after ? 1 : 0), states.length - 1)];
  }

  /** The dry run of a stored patch over a root: the root after each op (a refused op changes nothing). */
  private states(slot: Node, root: Node): Node[] | undefined {
    let byRoot = this.dry.get(slot);
    let states = byRoot?.get(root);
    if (states) return states;
    const { patch } = patchFromNode(slot);
    if (!patch) return undefined;
    states = [root];
    const work = new Work(root);
    for (let i = 0; i < patch.ops.length; i++) {
      const failed = work.apply(patch.ops[i], i);
      states.push(failed ? states[states.length - 1] : work.finalize());
    }
    if (!byRoot) this.dry.set(slot, (byRoot = new Map()));
    byRoot.set(root, states);
    return states;
  }

  /** A node's params (by its kind, when the language has it), custom data and args; not its children. */
  private node(lang: Language | undefined, n: Node, path: TreePath, emit: Emit) {
    const spec: KindSpec | undefined = lang ? own(lang.kinds, n.kind) : undefined;
    if (n.params) this.fields(spec?.params, n.params, [...path, 'params'], emit);
    if (n.custom) this.untyped(n.custom, [...path, 'custom'], emit);
    if (n.args) {
      const specs = spec?.data?.args;
      n.args.forEach((v, i) => {
        if (typeof v !== 'object' && !(typeof v === 'string' && specs?.length)) return;
        if (specs?.length) this.value(specs[Math.min(i, specs.length - 1)], v, [...path, 'args', i], emit);
        else this.untyped(v, [...path, 'args', i], emit);
      });
    }
  }

  /**
   * A record's values by its fields' types: a string only where a type may hold a ref, an object always (an atom in it
   * is a ref whatever its type); a primitive never allocates.
   */
  private fields(specs: Fields | undefined, values: Readonly<Record<string, Value>>, path: TreePath, emit: Emit) {
    for (const key in values) {
      const v = values[key];
      if (typeof v === 'string') {
        const spec = specs && own(specs, key);
        if (spec && holds(spec)) this.value(spec, v, [...path, key], emit);
      } else if (typeof v === 'object' && v !== null) {
        const spec = specs && own(specs, key);
        if (spec) this.value(spec, v, [...path, key], emit);
        else this.untyped(v, [...path, key], emit);
      }
    }
  }

  /** A typed value: a string ref where the type says so, an address atom anywhere, a slot by its language. */
  private value(t: ParamType, v: Value, path: TreePath, emit: Emit) {
    if (typeof v === 'object' && v !== null) {
      if (!mayHoldAtom(t)) return;
      if (isAtomObject(v) || !holds(t)) return this.untyped(v, path, emit);
    }
    if (!holds(t)) return;
    switch (t.type) {
      case 'ref':
        if (typeof v === 'string' && t.in === undefined) emit(path, v);
        return;
      case 'list':
        if (Array.isArray(v)) v.forEach((x, i) => this.value(t.of, x, [...path, i], emit));
        else this.untyped(v, path, emit);
        return;
      case 'map':
        if (isRecord(v)) for (const k of Object.keys(v)) this.value(t.of, v[k], [...path, k], emit);
        else this.untyped(v, path, emit);
        return;
      case 'record':
        if (isRecord(v)) this.fields(t.fields, v, path, emit);
        else this.untyped(v, path, emit);
        return;
      case 'table':
        if (isRecord(v)) this.fields(t.columns, v, path, emit);
        else this.untyped(v, path, emit);
        return;
      case 'union': {
        const m = unionMember(t.of, v, { ...this.options, languages: this.resolve });
        if (m) this.value(m, v, path, emit);
        else this.untyped(v, path, emit);
        return;
      }
      case 'node': {
        const lang = isNode(v) ? this.resolve(t.language) : undefined;
        if (!lang || !isNode(v)) return this.untyped(v, path, emit);
        const patch = patchTarget(lang);
        if (patch?.override && patch.target) this.overrides(patch.target, v, path, emit);
        else if (patch) this.storedPatch(patch.target, v, path, emit);
        else this.slot(lang, v, path, emit);
        return;
      }
      default:
        this.untyped(v, path, emit);
    }
  }

  /**
   * A value no type reads: its address atoms, at any depth (a node in it is read as the record it is: its params,
   * custom data, args and children; never its remarks, which hold data). A string here is never a ref.
   */
  private untyped(v: Value, path: TreePath, emit: Emit, remarkOp?: 'op' | 'params') {
    if (typeof v !== 'object' || v === null || isColumn(v)) return;
    if (isAtomObject(v)) {
      if (isAddressAtom(v)) emit(path, v);
      return;
    }
    if (Array.isArray(v)) {
      for (let i = 0; i < v.length; i++) {
        const x = v[i];
        if (typeof x === 'object' && x !== null) this.untyped(x, [...path, i], emit);
      }
      return;
    }
    const r = v as Readonly<Record<string, Value>>;
    // a stored patch's `remark` op: its `remarks` param is remarks' data, never refs, as a node's own remarks
    const patch = r.kind === 'patch' && Array.isArray(r.children) ? (r.children as Value[]) : undefined;
    for (const k in r) {
      const x = r[k];
      if (k === 'remarks' && ('kind' in r || remarkOp === 'params')) continue;
      if (patch && k === 'children')
        patch.forEach((c, i) =>
          this.untyped(c, [...path, k, i], emit, isNode(c) && c.kind === 'remark' ? 'op' : undefined),
        );
      else if (typeof x === 'object' && x !== null)
        this.untyped(x, [...path, k], emit, remarkOp === 'op' && k === 'params' ? 'params' : undefined);
    }
  }

  /** A slot's body: its nodes' params, custom data and args, and its children. */
  private slot(lang: Language, n: Node, path: TreePath, emit: Emit) {
    this.node(lang, n, path, emit);
    n.children?.forEach((c, i) => this.slot(lang, c, [...path, 'children', i], emit));
  }

  /**
   * A use's overrides (a slot of `<language id>.override`): each op's value and embedded node walked as a stored
   * patch's are, by the target language; a relative ref there from the node the op writes, inside the instance: the
   * use's address (the walked node's, when the slot is its own param), then the op's ids from the instance's root (an
   * exposed step names no holder here). Its `at` and `parent` are read by def-refs.ts, never here.
   */
  private overrides(target: Language, n: Node, path: TreePath, emit: Emit) {
    const use = path.length === 2 && path[0] === 'params' ? this.at : undefined;
    (n.children ?? []).forEach((op, i) => {
      const params = op.params ?? {};
      const at = [...path, 'children', i, 'params'];
      const ids = (key: string): Address | undefined => {
        const v = own(params, key);
        const p = typeof v === 'string' || isAddressAtom(v) ? relativeOf(v as RefValue) : undefined;
        return p && p.up === 0 && p.segments.every((x) => typeof x === 'string') ? (p.segments as Address) : undefined;
      };
      const written = op.kind === 'insert' ? ids('parent') : ids('at');
      const step: Step = { slot: n, rel: path, op: i, after: true, override: true };
      const holder = (base: readonly string[], p: TreePath): Address | undefined => {
        if (!use || !written) return undefined;
        let a: Address | undefined = [...use, ...written, ...base];
        let x: Value | undefined = own(params, 'node');
        let up: Node | undefined;
        let k = 0;
        while (p[k] === 'children' && typeof p[k + 1] === 'number') {
          up = isNode(x) ? x : undefined;
          x = isNode(x) ? x.children?.[p[k + 1] as number] : undefined;
          a = a && isNode(x) && x.id !== undefined ? [...a, x.id] : undefined;
          k += 2;
        }
        const records = heldRecords(target);
        const place = records && { records, ...(up ? { parent: up.kind } : {}) };
        return holderOf(isNode(x) ? x : undefined, a, p.slice(k), place);
      };
      const inner =
        (base: readonly string[], from: TreePath): Emit =>
        (p, v, s) => {
          if (s || !relativeOf(v)) return emit(p, v, s);
          const h = holder(base, p.slice(from.length));
          emit(p, v, h ? { ...step, holder: h } : step);
        };
      const value = own(params, 'value');
      if (op.kind === 'set' && value !== undefined) {
        const key = own(params, 'key');
        const types = typeof key === 'string' && own(params, 'where') !== 'custom' ? keyTypes(target, key) : [];
        const base = [...at, 'value'];
        const emitValue: Emit = (p, v, s) => {
          if (s || !relativeOf(v)) return emit(p, v, s);
          const h = use && written ? [...use, ...written] : undefined;
          emit(p, v, h ? { ...step, holder: h } : step);
        };
        if (!types.length) this.untyped(value, base, emitValue);
        else {
          const seen = new Set<string>();
          for (const t of types)
            this.value(t, value, base, (p, v, s) => {
              const k = p.join('\u0000');
              if (seen.has(k)) return;
              seen.add(k);
              emitValue(p, v, s);
            });
        }
      }
      const node = own(params, 'node');
      if ((op.kind === 'insert' || op.kind === 'replace') && isNode(node)) {
        const base = op.kind === 'insert' && node.id !== undefined ? [node.id] : [];
        if (op.kind === 'insert' && node.id === undefined) return;
        this.slot(target, node, [...at, 'node'], inner(base, [...at, 'node']));
      }
    });
  }

  /**
   * A stored patch, by the stored-patch rule: `at` and `parent` resolved over the spec with the earlier ops applied;
   * an embedded node's refs and a `set` value's through the op. A `set` value is typed by its key across the target's
   * kinds, never by the node the dry run finds, so whether it is a ref never changes under a patch. A stored patch
   * inside an op's node or value carries its own step, its dry run started from the op's state.
   */
  private storedPatch(target: Language | undefined, n: Node, path: TreePath, emit: Emit) {
    const { patch } = patchFromNode(n);
    if (!patch) return;
    const outer = this.outer;
    const stepOf = (op: number, after: boolean): Step => ({
      slot: n,
      rel: path,
      op,
      after,
      ...(outer ? { outer } : {}),
    });
    patch.ops.forEach((op, i) => {
      const at = [...path, 'children', i, 'params'];
      if ('at' in op) emit([...at, 'at'], printAddress(op.at), stepOf(i, false));
      if ('parent' in op) emit([...at, 'parent'], printAddress(op.parent), stepOf(i, false));
      const through = stepOf(i, true);
      // a ref of the op's own content resolves through the op; a stored patch inside carries its own step; a relative
      // one from the node the op writes
      const base = [...at, op.op === 'set' ? 'value' : 'node'];
      const inner: Emit = (p, v, step) => {
        if (step || !relativeOf(v)) return emit(p, v, step ?? through);
        const records = heldRecords(target);
        // the holder's kind and parent read in the dry run's state before the op
        const place = records && { records, root: this.stateOf(stepOf(i, false)) };
        const holder = writtenHolder(op, p.slice(base.length), place);
        emit(p, v, holder ? { ...through, holder } : through);
      };
      this.outer = through;
      try {
        if (op.op === 'insert' || op.op === 'replace') {
          if (target) this.slot(target, op.node, [...at, 'node'], inner);
          else this.untyped(op.node, [...at, 'node'], inner);
        }
        if (op.op === 'set') {
          const types = target && (op.where ?? 'params') === 'params' ? keyTypes(target, op.key) : [];
          if (!types.length) this.untyped(op.value, [...at, 'value'], inner);
          else {
            const seen = new Set<string>();
            const once: Emit = (p, v, step) => {
              const k = p.join('\u0000');
              if (seen.has(k)) return;
              seen.add(k);
              inner(p, v, step);
            };
            for (const t of types) this.value(t, op.value, [...at, 'value'], once);
          }
        }
      } finally {
        this.outer = outer;
      }
    });
  }
}

/**
 * The address of the node a stored patch's op writes that holds a ref at `rel` in its content (from the embedded node,
 * or from a `set`'s value): the target of a `set`; an inserted node at its parent and id, a replacement at its
 * address, and their descendants by their ids. Undefined where a node on the way has no id or sits in a value.
 */
function writtenHolder(op: Op, rel: TreePath, place: RecordPlace | undefined): Address | undefined {
  if (op.op === 'set')
    return holderOf(
      { [op.where ?? 'params']: { [op.key]: op.value } },
      op.at,
      [op.where ?? 'params', op.key, ...rel],
      place,
    );
  if (op.op !== 'insert' && op.op !== 'replace') return undefined;
  let n: Node | undefined = op.node;
  let up: Node | undefined;
  let at: Address | undefined = op.op === 'replace' ? op.at : n.id !== undefined ? [...op.parent, n.id] : undefined;
  let i = 0;
  while (rel[i] === 'children' && typeof rel[i + 1] === 'number') {
    up = n;
    n = n?.children?.[rel[i + 1] as number];
    at = at && n?.id !== undefined ? [...at, n.id] : undefined;
    i += 2;
  }
  return holderOf(n, at, rel.slice(i), place && up ? { ...place, parent: up.kind } : place);
}
