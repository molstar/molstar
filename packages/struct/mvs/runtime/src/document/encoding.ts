/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { CanvasSaid } from './canvas.js';
import type { Branches } from './params.js';
import type { DocumentSaid, SaidCamera, SaidCell, SaidNode } from './record.js';

// A record as a session has it (`load.md §7`, The record): nodes and cells in rows, each naming another by its row. What
// a file has is read as anybody's: a record that has not this shape is none.

type Rest = Pick<SaidCell, 'state' | 'tags' | 'dependsOn'>;

/** Values, each once: a row names one by its place. */
class Table<T> {
  readonly list: T[] = [];
  readonly #at = new Map<string, number>();
  add(x: T): number {
    const key = JSON.stringify(x);
    let at = this.#at.get(key);
    if (at === undefined) {
      at = this.list.push(x) - 1;
      this.#at.set(key, at);
    }
    return at;
  }
}

/** The start all of `refs` have, to the last `:` in it. */
function startOf(refs: readonly string[]): string {
  let start = refs[0] ?? '';
  for (const r of refs) while (!r.startsWith(start)) start = start.slice(0, -1);
  return start.slice(0, start.lastIndexOf(':') + 1);
}

export function encodeSaid(said: DocumentSaid | CanvasSaid): object {
  if (!('cells' in said)) return said;
  const nodeAt = new Map(said.nodes.map((n, i) => [n.id, i]));
  const cellAt = new Map(said.cells.map((c, i) => [c.ref as string, i]));
  const start = startOf(said.cells.map((c) => c.ref));
  const kinds = new Table<string>();
  const looks = new Table<Branches>();
  const nodes = said.nodes.map((n) => {
    const row: unknown[] = [n.id, nodeAt.get(n.parent) ?? -1, n.key, n.n, n.own];
    if (n.all !== n.own) row.push(n.all);
    return row;
  });
  const cells = said.cells.map((c) => {
    const { state, tags, dependsOn } = c;
    const rest = { ...(state ? { state } : {}), ...(tags ? { tags } : {}), ...(dependsOn ? { dependsOn } : {}) };
    const hasRest = Object.keys(rest).length > 0;
    const row: unknown[] = [
      c.ref.slice(start.length),
      nodeAt.get(c.node) ?? -1,
      // (a parent that is no cell of it: by name)
      cellAt.get(c.parent) ?? c.parent,
      kinds.add(c.transformer),
      c.version,
    ];
    if (c.branches || hasRest) row.push(c.branches ? looks.add(c.branches) : -1);
    if (hasRest) row.push(rest);
    return row;
  });
  const { camera } = said;
  return { rows: 1, start, kinds: kinds.list, looks: looks.list, nodes, cells, ...(camera ? { camera } : {}) };
}

const isText = (v: unknown): v is string => typeof v === 'string';
const isWhole = (v: unknown): v is number => Number.isInteger(v);
const isObject = (v: unknown): v is Record<string, unknown> => typeof v === 'object' && v !== null && !Array.isArray(v);
const areTexts = (v: unknown): v is string[] => Array.isArray(v) && v.every(isText);
const isTexts = (v: unknown): v is Record<string, string> => isObject(v) && Object.values(v).every(isText);
/** A value in a list of one, or nothing. */
const isOne = (v: unknown) => v === undefined || (Array.isArray(v) && v.length === 1);

const isState = (v: unknown) =>
  isObject(v) && Object.entries(v).every(([k, x]) => (k === 'hiddenParts' ? areTexts(x) : typeof x === 'boolean'));
const isRest = (v: unknown): v is Rest =>
  isObject(v) &&
  (v.state === undefined || isState(v.state)) &&
  (v.tags === undefined || areTexts(v.tags)) &&
  (v.dependsOn === undefined || areTexts(v.dependsOn));
const isCamera = (v: unknown): v is SaidCamera =>
  isObject(v) && isText(v.digest) && (v.due === undefined || v.due === 'apply' || v.due === 'orientation');

function documentOf(v: Record<string, unknown>): DocumentSaid | undefined {
  const { start, kinds, looks, nodes: ns, cells: cs, camera } = v;
  if (!isText(start) || !areTexts(kinds) || !Array.isArray(looks) || !looks.every(isTexts)) return undefined;
  if (!Array.isArray(ns) || !Array.isArray(cs) || (camera !== undefined && !isCamera(camera))) return undefined;
  if (![...ns, ...cs].every(Array.isArray)) return undefined;
  const nodes: SaidNode[] = [];
  for (const [id, parent, key, n, own, all = own] of ns) {
    if (!isText(id) || !isText(key) || !isWhole(n) || !isText(own) || !isText(all)) return undefined;
    // (a parent is before its children, so no row is its own ancestor)
    if (!isWhole(parent) || parent < -1 || parent >= nodes.length) return undefined;
    nodes.push({ id, parent: parent < 0 ? '' : nodes[parent].id, key, n, own, all });
  }
  const cells: SaidCell[] = [];
  for (const [ref, node, parent, kind, version, look = -1, rest = {}] of cs) {
    if (!isText(ref) || !isWhole(node) || !isWhole(kind) || !isText(version) || !isWhole(look)) return undefined;
    const under = isWhole(parent) && parent >= 0 && parent < cells.length ? cells[parent].ref : parent;
    if (!isText(under) || !kinds[kind] || (look !== -1 && !looks[look]) || !isRest(rest)) return undefined;
    cells.push({
      ref: start + ref,
      node: nodes[node]?.id ?? '',
      parent: under,
      transformer: kinds[kind],
      version,
      ...(look >= 0 ? { branches: looks[look] } : {}),
      ...rest,
    });
  }
  return { nodes, cells, ...(camera ? { camera } : {}) };
}

const isCanvas = (v: Record<string, unknown>) =>
  isObject(v.nodes) &&
  Object.values(v.nodes).every(isObject) &&
  isObject(v.items) &&
  Object.values(v.items).every(
    (i) =>
      isObject(i) &&
      isOne(i.before) &&
      Array.isArray(i.said) &&
      i.said.length > 0 &&
      i.said.every((s) => isObject(s) && isText(s.document) && isText(s.said) && isOne(s.wrote)),
  );

/** The record a file has, or none. */
export function decodeSaid(v: unknown): DocumentSaid | CanvasSaid | undefined {
  if (!isObject(v)) return undefined;
  if (v.rows === 1) return documentOf(v);
  return isCanvas(v) ? (v as unknown as CanvasSaid) : undefined;
}
