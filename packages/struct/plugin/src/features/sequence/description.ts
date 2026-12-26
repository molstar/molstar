/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a person changed in a structure's description (plugin › Sequence › Tracks, Edits): told from the description as
// the plugin made it, by the nodes' ids, kept by the structure and put on its next description.

import { Mat4 } from '@molstar/core/math/linear-algebra';
import { applyPatch, diff, type Op } from '@molstar/core/repr/patch';
import { isAddressAtom, type Node, own, resolveAddress, sameRevision, type Value } from '@molstar/core/repr/tree';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { Unit } from '@molstar/model/model/structure/structure/unit';
import { SeqPatchOptions } from '@molstar/seq-viewer/headless';
import type { Ref } from '../../models/scene-types.js';
import { chainOf } from './describe.js';
import { type BandEdit, type BandEdits, sameOrder } from './edits.js';

/** A structure's description as the plugin made it: the base a person's edits are told from. */
export interface Described {
  readonly structure: Ref;
  /** The structure's identity (`identityOf`): what its edits are kept by. */
  readonly of: string;
  readonly root: Node;
  /** Its chains by their id in it (`unitsOf`). */
  readonly units: Units;
  /** It with its edits put on, as it was first shown. */
  readonly edited: Node;
  /** The structure's edits that are in it, and those it has no place for now. */
  readonly applied: BandEdits;
  readonly waiting: BandEdits;
}

type Units = ReadonlyMap<string, string>;

/** What a unit's operator does to its chain, a move of the whole structure taken out (one matrix, reused). */
function copyAt(s: Structure, u: Unit, out: Mat4): Mat4 {
  const { matrix } = u.conformation.operator;
  return s.coordinateSystem.isIdentity ? Mat4.copy(out, matrix) : Mat4.mul(out, s.coordinateSystem.inverse, matrix);
}
const [copyA, copyB] = [Mat4(), Mat4()];

/** A chain and its copy by what its operator does: names can be equal (each assembly of a file has its `ASM_1`). */
function unitKey(s: Structure, u: Unit.Atomic): string {
  // `+ 0`: never `-0`
  return [chainOf(u), ...Array.from(copyAt(s, u, copyA), (v) => Math.round(v * 1000) / 1000 + 0)].join(' ');
}

/** Whether two keys are of one copy (its numbers as near as their rounding). */
function sameUnit(a: string | undefined, b: string): boolean {
  if (a === undefined || a === b) return a === b;
  const [x, y] = [a.split(' '), b.split(' ')];
  return (
    x.length === y.length && x.every((v, i) => v === y[i] || (i > 0 && Math.abs(Number(v) - Number(y[i])) < 0.005))
  );
}

/** The chains of a description by their id in it (`u<i>`, `h<i>`: a place), each its chain under its operator. */
export function unitsOf(structure: Structure, root: Node): Units {
  const byName = new Map<string, Unit.Atomic>();
  for (const u of structure.units) {
    if (!Unit.isAtomic(u) || !u.elements.length) continue;
    const chain = chainOf(u);
    // a chain of one copy, and a row that stands for its copies, name no operator
    for (const k of [chain, `${chain}\0${u.conformation.operator.name}`]) if (!byName.has(k)) byName.set(k, u);
  }
  const out = new Map<string, string>();
  for (const { id, params } of resolveAddress(root, ['data', 'structure'])?.children ?? []) {
    const chain = String(params?.chain);
    const u = byName.get(params?.operator === undefined ? chain : `${chain}\0${params.operator}`);
    if (id !== undefined && u) out.set(id, unitKey(structure, u));
  }
  return out;
}

/**
 * Whether two versions of a structure have the same chains under the same operators, in the same order: a moved one
 * has. Asked at each frame: nothing allocated.
 */
export function sameUnits(a: Structure, b: Structure): boolean {
  if (a.units.length !== b.units.length) return false;
  for (let i = 0; i < a.units.length; i++) {
    const [u, v] = [a.units[i], b.units[i]];
    const [p, q] = [u.conformation.operator, v.conformation.operator];
    if (u.kind !== v.kind || p.name !== q.name) return false;
    if (p.matrix !== q.matrix && !Mat4.areEqual(copyAt(a, u, copyA), copyAt(b, v, copyB), 0.005)) return false;
    if (Unit.isAtomic(u) && Unit.isAtomic(v) && chainOf(u) !== chainOf(v)) return false;
  }
  return true;
}

/** Whether both describe one complex: what the link joined to the structure stands. */
export const sameComplex = (a: Node, b: Node): boolean => {
  const [x, y] = [a, b].map((r) => resolveAddress(r, ['data', 'structure']));
  return !!x && !!y && sameRevision(x, y);
};

const childIds = (root: Node, at: readonly string[]) =>
  (resolveAddress(root, at)?.children ?? []).flatMap((c) => (c.id === undefined ? [] : [c.id]));

const isRecord = (v: unknown): v is Record<string, unknown> =>
  !!v && typeof v === 'object' && (Object.getPrototypeOf(v) ?? Object.prototype) === Object.prototype;

/** A value as plain data, its addresses as text (a normalized spec's are atoms, which a session would not keep). */
function plain<T>(v: T): T {
  if (isAddressAtom(v)) return v.text as T;
  if (Array.isArray(v)) return v.map(plain) as T;
  // a column or another atom as it is: only records are walked
  if (!isRecord(v)) return v;
  return Object.fromEntries(Object.entries(v).map(([k, x]) => [k, plain(x)])) as T;
}

const valueAt = (n: Node | undefined, op: { key: string; where?: 'params' | 'custom' }): Value | undefined => {
  const params = n?.[op.where ?? 'params'];
  return params && plain(own(params, op.key));
};

/** The chain a path is of, by the description's own ids: a chain's section or chip, its node, a track's data of it. */
function chainIn(path: readonly unknown[], root: Node): string | undefined {
  const [top, second, third, fourth] = path;
  if (top === 'data') return String(second === 'structure' ? third : (/-(u\d+)$/.exec(String(second))?.[1] ?? ''));
  if (top !== 'views') return undefined;
  const chip = path.length > 3 && resolveAddress(root, path.slice(0, 4) as string[])?.kind === 'block';
  return String(chip && fourth !== 'chain' ? fourth : third);
}

/** The addresses in a value, as paths. */
function eachAddress(v: unknown, f: (path: readonly unknown[]) => void): void {
  if (isAddressAtom(v)) return f(v.pattern.segments);
  if (Array.isArray(v)) for (const x of v) eachAddress(x, f);
  else if (isRecord(v)) for (const k in v) eachAddress(v[k], f);
}

/**
 * The chains an op names by their place: in its path, the addresses it writes and the data its layer draws. Never in
 * its words: a label may read "u1".
 */
function unitsNamed(op: Op, root: Node, units: Units): BandEdit['units'] {
  let out: Record<string, string> | undefined;
  const name = (path: readonly unknown[]) => {
    const id = chainIn(path, root);
    const unit = id === undefined ? undefined : units.get(id);
    if (unit !== undefined) (out ??= {})[id!] = unit;
  };
  if ('at' in op) {
    name(op.at);
    const data = op.at[0] === 'views' && op.at.length > 4 && resolveAddress(root, op.at.slice(0, 5))?.params?.data;
    // (as the plugin writes it, a text; as a spec reads it, an address)
    if (typeof data === 'string') name(data.split('/').slice(1));
    else eachAddress(data, name);
  }
  if ('parent' in op) name(op.parent);
  eachAddress('node' in op ? op.node : 'value' in op ? op.value : undefined, name);
  return out;
}

/** What `edited` changed of the description, as edits another description can take. */
export function editsOf({ root, units }: Pick<Described, 'root' | 'units'>, edited: Node): BandEdit[] {
  return diff(root, edited).ops.map((o) => {
    const named = unitsNamed(o, root, units);
    const op = plain(o);
    const edit: { -readonly [K in keyof BandEdit]: BandEdit[K] } = named ? { op, units: named } : { op };
    if (op.op === 'set' || op.op === 'unset') {
      const was = valueAt(resolveAddress(root, op.at), op);
      if (was !== undefined) edit.was = was;
    } else if (op.op === 'move' || op.op === 'insert') {
      const id = op.op === 'move' ? op.at[op.at.length - 1] : op.node.id;
      const order = childIds(edited, op.parent);
      if (id !== undefined) edit.after = order.slice(0, order.indexOf(id)).reverse();
      if (op.op === 'move') edit.order = childIds(root, op.parent);
    }
    return edit;
  });
}

/** What an edit is of: a node's param, a node placed or removed. */
const subject = ({ op, units }: BandEdit) => {
  const { at, parent, key, where, node } = op as Partial<Record<string, any>>;
  return JSON.stringify([op.op === 'unset' ? 'set' : op.op, at ?? [parent, node?.id], key, where, units]);
};
/** Edits by what they are of together: the moves under a node are one order, told by another move of the same. */
function grouped(edits: BandEdits): Map<string, BandEdit[]> {
  const out = new Map<string, BandEdit[]>();
  for (const e of edits) {
    const key = e.op.op === 'move' ? JSON.stringify(e.op.parent) : subject(e);
    const list = out.get(key);
    if (list) list.push(e);
    else out.set(key, [e]);
  }
  return out;
}

/**
 * The edits of a description after one made in it: what it did not touch stays as it was made (its neighbours may be
 * tracks that are not here now), and so do those with no place here, but one it says anew.
 */
export function editsAfter(d: Described, root: Node): BandEdits {
  const made = grouped(d.applied);
  const before = grouped(editsOf(d, d.edited));
  const after = grouped(editsOf(d, root));
  const changed: BandEdit[] = [];
  const out: BandEdit[] = [];
  for (const [key, list] of after) {
    const own = made.get(key);
    if (own && sameRevision(before.get(key) as never, list as never)) out.push(...own);
    else {
      out.push(...list);
      changed.push(...list);
    }
  }
  // one that changes nothing here (a track after one that is not there)
  const idle = [...made].flatMap(([key, list]) => (before.has(key) || after.has(key) ? [] : list));
  const anew = new Set(changed.map(subject));
  return [...d.waiting.filter((e) => !anew.has(subject(e))), ...idle, ...out];
}

/** `edit`'s op on `root` (`next` with the edits before it): where it lands; none when it does not apply there. */
function opOn(edit: BandEdit, root: Node, next: Node, units: Units): Op | undefined {
  for (const id in edit.units) if (!sameUnit(units.get(id), edit.units[id])) return undefined;
  const { op } = edit;
  if (op.op === 'set' || op.op === 'unset') {
    const n = resolveAddress(root, op.at);
    return n && sameRevision(valueAt(n, op), edit.was) ? op : undefined;
  }
  if (op.op !== 'move' && op.op !== 'insert') return op;
  if (edit.order && !sameOrder(edit.order, childIds(next, op.parent))) return undefined;
  if (!edit.after) return op;
  const there = new Set(childIds(root, op.parent));
  return { ...op, place: { after: edit.after.find((id) => there.has(id)) ?? null } };
}

/**
 * A description with a structure's edits: the root to show, the edits in it, and those that do not apply to it now (a
 * track not there, a chain not shown, another copy, a value the description says otherwise). All are kept: showing
 * changes none.
 */
export function withEdits(
  next: Node,
  units: Units,
  edits: BandEdits,
): { readonly root: Node; readonly applied: BandEdits; readonly waiting: BandEdits } {
  let root = next;
  const applied: BandEdit[] = [];
  const waiting: BandEdit[] = [];
  for (const edit of edits) {
    const op = opOn(edit, root, next, units);
    const r = op && applyPatch(root, { ops: [op] }, SeqPatchOptions);
    if (r?.ok) root = r.root;
    (r?.ok ? applied : waiting).push(edit);
  }
  return { root, applied, waiting };
}
