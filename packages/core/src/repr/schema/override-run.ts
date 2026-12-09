/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The override dry run on an instance skeleton (_spec/schema.md "Definitions", The instance skeleton;
// _spec/definitions.md "The surface"): a use's `set` read op by op over ids, each address read by the one reader of
// its form (`overrideForm`, ops.ts) and judged on the surface, and the patch work's ops applied to ids, refused for the
// same reasons (a test holds them equal). `Skeletons` places instances with it (skeleton.ts).

import { isUnder } from '../tree/address.js';
import {
  type Address,
  type AddressPattern,
  IdPattern,
  isNode,
  KindPattern,
  type Node,
  OperatorKinds,
} from '../tree/index.js';
import type { DefinitionsSpec } from './definitions.js';
import { type IdOp, type Op, overrideForm, type Place, readIdOps } from './ops.js';
import {
  childOf,
  findPath,
  type InstanceProblem,
  onSurface,
  type OverrideAddress,
  type OverrideReport,
  type OverrideTarget,
  type SkeletonNode,
  type SkeletonProblem,
  type Skeletons,
} from './skeleton.js';

/**
 * An override's address read in an instance (_spec/definitions.md "The surface"): from its root (`.`, `./a/b`), its
 * ids then at most one exposed step, last (`./x/(exposed y)`: the node `y` the use `x` exposes). An address from the
 * root, one stepping above the instance, or one with any other form names no node an override may.
 */
export function targetIn(d: DefinitionsSpec, inst: SkeletonNode, p: AddressPattern): OverrideTarget {
  const f = overrideForm(d.exposed, p);
  if ('malformed' in f) return { wrong: f.malformed, malformed: true };
  const n = findPath(inst, f.ids);
  if (!n) return { missing: true };
  if (f.exposed === undefined) return { path: f.ids };
  if (!n.instance) return { wrong: 'An exposed step follows a use' };
  if (!n.instance.exposes.has(f.exposed)) return { wrong: 'Not a name the definition exposes' };
  // a name whose node an earlier op removed names nothing
  const e = n.instance.exposes.get(f.exposed);
  const path = e && [...f.ids, ...e];
  return path && findPath(inst, path) ? { path } : { missing: true };
}

/**
 * Dry-runs a use's `set` over an instance's ids, op by op: an op whose address is wrong, or names a node off the
 * surface (or any op but `set`, `unset` and `remark`, or a `remove` or `move` with `child`, at the root), is reported
 * and skipped; one whose node is gone, or that the patch work would refuse, is skipped; an inserted use with no instance
 * is reported, and is the instance's problem.
 */
export function runOverride(
  sk: Skeletons,
  inst: SkeletonNode,
  set: Node,
  depth: { value: number },
  report?: OverrideReport,
  address?: OverrideAddress,
): SkeletonNode | SkeletonProblem {
  let problem: SkeletonProblem | undefined;
  for (const o of readIdOps(set)) {
    const r = overrideOpIn(sk, inst, o, depth, report, address);
    if (r === undefined) continue;
    if (typeof r === 'string') problem ??= r;
    else inst = r;
  }
  return problem ?? inst;
}

/**
 * One op of a use's `set` dry-run on the instance the earlier ops left: the next instance, undefined when the op is
 * skipped (its address wrong, off the surface, naming no node, or refused as the patch work refuses it), or the
 * problem of an inserted use with no instance (reported). `address` reads its addresses (by default `target`).
 */
export function overrideOpIn(
  sk: Skeletons,
  inst: SkeletonNode,
  o: IdOp,
  depth: { value: number },
  report?: OverrideReport,
  address?: OverrideAddress,
): SkeletonNode | InstanceProblem | undefined {
  const owner = inst.instance!.owner;
  const at = (o: IdOp, key: 'at' | 'parent', root: SkeletonNode): Address | undefined => {
    const p = o[key];
    if (!p) return undefined;
    const t = address ? address(o, key, root) : sk.target(root, p);
    if ('wrong' in t) report?.(o.index, key, t.malformed ? 'op' : 'surface', t.wrong);
    if (!('path' in t)) return undefined;
    if (!t.path.length) {
      // with `child`, `at` is a parent: the instance's root holds children as any parent
      if (key === 'at' && o.child === undefined && o.op !== 'set' && o.op !== 'unset' && o.op !== 'remark') {
        report?.(
          o.index,
          key,
          'surface',
          "At the instance's root only set, unset and remark apply, or a remove or move by child",
        );
        return undefined;
      }
      return t.path;
    }
    if (!onSurface(root, t.path)) {
      report?.(o.index, key, 'surface', 'A node off the surface: its def does not expose it');
      return undefined;
    }
    return t.path;
  };
  const a = o.at ? at(o, 'at', inst) : undefined;
  const p = o.parent ? at(o, 'parent', inst) : undefined;
  if ((o.at && !a) || (o.parent && !p)) return undefined;
  // at `.` too, though the instance root's own children are always on its surface (_spec/definitions.md "The
  // surface"): no child there is off it
  if (a && o.child !== undefined) {
    // a child with an id taken by index is that node: on the surface as by its address
    const c = findPath(inst, a)?.children[o.child];
    if (c?.id !== undefined && !onSurface(inst, [...a, c.id])) {
      report?.(o.index, 'at', 'surface', 'A node off the surface: its def does not expose it');
      return undefined;
    }
  }
  const op = plainOp(o, a, p);
  if (!op) return undefined;
  const r = applyIdOp(inst, op, (n) => sk.build(n, depth, owner));
  if (typeof r === 'string') {
    // an inserted use whose def has no body is a leaf, unresolved where it sits (Skeletons.build)
    report?.(o.index, 'node', r, problemMessage(r));
    return r;
  }
  return r || undefined;
}

/** What an inserted use's missing instance is, said at the op. */
function problemMessage(p: InstanceProblem): string {
  switch (p) {
    case 'cycle':
      return 'The inserted use reaches the definition it sits in';
    case 'reach':
      return "The inserted use's definition reaches a cycle of definitions";
    case 'nesting':
      return 'The inserted use nests past the bound';
    case 'nodes':
      return 'The instances place more values (nodes, list items, record fields) than the bound';
  }
}

/** An op of ids from an override's op, its addresses read to paths from the instance's root. */
function plainOp(o: IdOp, at: Address | undefined, parent: Address | undefined): Op | undefined {
  switch (o.op) {
    case 'set':
    case 'unset':
    case 'remark':
    case 'set-rows':
      // what they change is no id: they need their node, already found
      return undefined;
    case 'remove':
      return at ? { op: 'remove', at, ...(o.child !== undefined ? { child: o.child } : {}) } : undefined;
    case 'insert':
      return parent && o.place && o.node ? { op: 'insert', parent, place: o.place, node: o.node } : undefined;
    case 'move':
      return at && parent && o.place
        ? {
            op: 'move',
            at,
            ...(o.child !== undefined ? { child: o.child } : {}),
            parent,
            place: o.place,
            ...(o.rename !== undefined ? { rename: o.rename } : {}),
          }
        : undefined;
    case 'replace':
      return at && o.node ? { op: 'replace', at, node: o.node } : undefined;
  }
}

/**
 * Whether a parent has a child without an id: a place or a target by id under it is refused (one form per parent);
 * an index and `child` are read under any parent.
 */
const anonymous = (n: SkeletonNode) => n.children.some((c) => c.id === undefined);

/**
 * Where a place puts a node among a parent's children (the node itself out of them); -1 when it names no sibling or
 * its index is past them.
 */
function position(children: readonly SkeletonNode[], place: Place): number {
  if ('index' in place) return place.index <= children.length ? place.index : -1;
  if ('last' in place) return children.length;
  if (place.after === null) return 0;
  const i = children.findIndex((c) => c.id === place.after);
  return i < 0 ? -1 : i + 1;
}

/** The skeleton with the node at `path` made `f(node)`, the nodes on the way copied, the rest shared. */
function update(n: SkeletonNode, path: Address, i: number, f: (n: SkeletonNode) => SkeletonNode) {
  if (i === path.length) return f(n);
  const k = n.children.findIndex((c) => c.id === path[i]);
  const children = n.children.slice();
  children[k] = update(n.children[k], path, i + 1, f);
  return { ...n, children };
}

/**
 * The instances on the way to `path` with their exposed names rewritten (`fn` from an id path from the root to the
 * new one, undefined when it names nothing), as refs follow a move or dangle on a remove.
 */
function rewrite(
  n: SkeletonNode,
  path: Address,
  i: number,
  prefix: Address,
  fn: (abs: Address) => Address | undefined,
): SkeletonNode {
  let instance = n.instance;
  if (instance) {
    let changed = false;
    const exposes = new Map<string, Address | undefined>();
    for (const [name, e] of instance.exposes) {
      const w = e && fn([...prefix, ...e]);
      const rel = w && isUnder(w, prefix) ? w.slice(prefix.length) : undefined;
      if (rel?.join('/') !== e?.join('/')) changed = true;
      exposes.set(name, rel);
    }
    if (changed) instance = { ...instance, exposes };
  }
  let children = n.children;
  if (i < path.length) {
    const k = children.findIndex((c) => c.id === path[i]);
    const c = rewrite(children[k], path, i + 1, [...prefix, path[i]], fn);
    if (c !== children[k]) {
      const copy = children.slice();
      copy[k] = c;
      children = copy;
    }
  }
  return instance === n.instance && children === n.children ? n : { ...n, children, instance };
}

/**
 * Applies one op to a skeleton's ids, as the patch work does (_spec/patches.md "Patches", Eight ops): the new root,
 * or false when the work would refuse it (a node or parent missing, the root removed or moved, an id missing,
 * malformed or taken, a place naming no sibling, a move under itself, a parent with an id-less child, an id-less node
 * placed by id), or the problem of a node `make` could not build. Values are not read: `set`, `unset`, `remark` and
 * `set-rows` need their node.
 */
export function applyIdOp<P extends string>(
  root: SkeletonNode,
  op: Op,
  make: (n: Node) => SkeletonNode | P,
): SkeletonNode | false | P {
  switch (op.op) {
    case 'set':
    case 'unset':
    case 'remark':
    case 'set-rows':
      return findPath(root, op.at) ? root : false;
    case 'insert': {
      const p = findPath(root, op.parent);
      const n = op.node;
      const byIndex = 'index' in op.place;
      // by index, an operator form too: a data form, no id and no children
      const form = isNode(n) && OperatorKinds.has(n.kind) && n.id === undefined && !n.children;
      const kind = isNode(n) && (KindPattern.test(n.kind) || (byIndex && form));
      if (!p || !kind || (!byIndex && anonymous(p))) return false;
      // by index, a node with no id too
      if (n.id !== undefined || !byIndex)
        if (n.id === undefined || !IdPattern.test(n.id) || childOf(p, n.id)) return false;
      const i = position(p.children, op.place);
      if (i < 0) return false;
      const s = make(n);
      if (typeof s === 'string') return s;
      return update(root, op.parent, 0, (x) => ({
        ...x,
        children: [...x.children.slice(0, i), s, ...x.children.slice(i)],
      }));
    }
    case 'remove': {
      const t = taken(root, op.at, op.child);
      if (!t) return false;
      const r = update(root, t.from, 0, (x) => ({ ...x, children: without(x.children, t.i) }));
      return t.at ? rewrite(r, t.from, 0, [], (abs) => (isUnder(abs, t.at!) ? undefined : abs)) : r;
    }
    case 'move': {
      if (op.rename !== undefined && !IdPattern.test(op.rename)) return false;
      const t = taken(root, op.at, op.child);
      const dst = findPath(root, op.parent);
      if (!t || !dst || (t.at && isUnder(op.parent, t.at))) return false;
      const d = t.node;
      // no op takes an id away
      if (d.id === undefined && op.rename !== undefined) return false;
      const place = op.place;
      if (!('index' in place) && anonymous(dst)) return false;
      // a node with no id takes an index place wherever it goes
      if (d.id === undefined && !('index' in place)) return false;
      const id = op.rename ?? d.id;
      const there = id !== undefined ? childOf(dst, id) : undefined;
      if (there && there !== d) return false;
      if (!('last' in place) && !('index' in place) && place.after !== null) {
        const k = childOf(dst, place.after);
        if (!k || k === d) return false;
      }
      const out = update(root, t.from, 0, (x) => ({ ...x, children: without(x.children, t.i) }));
      const moved = { ...d, id };
      const into = findPath(out, op.parent)!;
      const j = position(into.children, place);
      if (j < 0) return false;
      const done = update(out, op.parent, 0, (x) => ({
        ...x,
        children: [...x.children.slice(0, j), moved, ...x.children.slice(j)],
      }));
      if (!t.at || id === undefined) return done;
      const to = [...op.parent, id];
      const from = t.at;
      return rewrite(done, t.from, 0, [], (abs) => (isUnder(abs, from) ? [...to, ...abs.slice(from.length)] : abs));
    }
    case 'replace': {
      const d = findPath(root, op.at);
      const n = op.node;
      if (!d || !isNode(n) || !KindPattern.test(n.kind) || n.id !== d.id) return false;
      const s = make(n);
      if (typeof s === 'string') return s;
      // a name below it names the node at the same ids in the new content, as a ref does
      return update(root, op.at, 0, (x) => ({
        ...s,
        id: x.id,
        instance: s.instance ?? (op.at.length ? undefined : x.instance),
      }));
    }
  }
}

/**
 * The node a remove or a move takes, as the patch work reads its target: by address (its parent without a child with
 * no id), or with `child` its parent's child at that index; its parent's path, its index, and its own path when it has
 * an id. Undefined when the work would refuse it.
 */
function taken(
  root: SkeletonNode,
  at: Address,
  child: number | undefined,
): { from: Address; i: number; node: SkeletonNode; at?: Address } | undefined {
  if (child !== undefined) {
    const p = findPath(root, at);
    const node = p?.children[child];
    if (!node) return undefined;
    return { from: at, i: child, node, ...(node.id !== undefined ? { at: [...at, node.id] } : {}) };
  }
  if (!at.length) return undefined;
  const from = at.slice(0, -1);
  const p = findPath(root, from);
  const node = p && childOf(p, at[at.length - 1]);
  if (!p || !node || anonymous(p)) return undefined;
  return { from, i: p.children.indexOf(node), node, at };
}

const without = (xs: readonly SkeletonNode[], i: number) => [...xs.slice(0, i), ...xs.slice(i + 1)];

/** A skeleton of a written node with no definitions read: ids and kinds (the dry run's own test reads it). */
export function plainSkeleton(n: Node): SkeletonNode {
  return { id: n.id, kind: n.kind, children: (n.children ?? []).map(plainSkeleton) };
}

/**
 * Applies ops to a skeleton's ids in order, stopping at the first the patch work would refuse: the new root, or the
 * index of that op. What `applyPatch` does to ids, all or nothing (a test holds them equal).
 */
export function dryRunIds(root: SkeletonNode, ops: readonly Op[]): SkeletonNode | number {
  let r = root;
  for (let i = 0; i < ops.length; i++) {
    const next = applyIdOp(r, ops[i], plainSkeleton);
    if (!next || typeof next === 'string') return i;
    r = next;
  }
  return r;
}
