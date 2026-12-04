/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A part of a node that is not a structure (plugin › Selection › A selection of any kind): which scene node a pick of a
// volume, a shape or a particle list is in, what that node draws now (its data), and the pick written as a `NodePart`
// (plain JSON: indices as ranges). The click path's: small and eager; the set operations are the kinds' chunk
// (`kinds.ts`).

import type { StateObjectCell } from '@molstar/core/state';
import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import type { Loci } from '@molstar/model/model/loci';
import type { PluginContext } from '@molstar/plugin/context';
import { EngineObjectTypes } from '../models/scene-kinds.js';
import type { Granularity, IndexRanges, NodeKind, NodeLevel, NodePart, Ref, SelectionLevels } from './types.js';

/** The engine's data a node part addresses: a volume's `Volume`, a shape's `Shape`, a list's `ParticleList`. */
export interface NodeData {
  readonly kind: NodeKind;
  readonly data: unknown;
}

/** The kind of a pick that is a node part, else none (atoms, bonds, nothing). */
export function nodeKindOf(loci: Loci): NodeKind | undefined {
  switch (loci.kind) {
    case 'volume-loci':
    case 'isosurface-loci':
    case 'cell-loci':
    case 'segment-loci':
      return 'volume';
    case 'shape-loci':
    case 'group-loci':
      return 'shape';
    case 'particle-loci':
      return 'particles';
    default:
      return undefined;
  }
}

const RepresentationTypes: Record<NodeKind, string> = {
  volume: EngineObjectTypes.volumeRepresentation,
  shape: EngineObjectTypes.shapeRepresentation,
  particles: EngineObjectTypes.particleRepresentation,
};

type ReprData = { repr?: { getAllLoci?(): readonly Loci[] }; sourceData?: unknown };

/** What a representation cell draws: a shape's `Shape` (its loci's), else its source data (the volume, the list). */
function drawnBy(cell: StateObjectCell, kind: NodeKind): unknown {
  const d = cell.obj?.data as ReprData | undefined;
  if (!d) return undefined;
  if (kind === 'shape') {
    const l = d.repr?.getAllLoci?.()[0] as { shape?: unknown } | undefined;
    return l?.shape;
  }
  return d.sourceData;
}

/** The data a pick's loci is of (its volume, shape or list). */
function dataOfLoci(loci: Loci): unknown {
  const l = loci as { volume?: unknown; shape?: unknown; particles?: unknown };
  return l.volume ?? l.shape ?? l.particles;
}

/**
 * The scene node a pick of a volume, a shape or a list is in: the representation drawing its data, then its first
 * ancestor that is a node of that kind (`isNode`: the scene's). None for a measurement (a shape of its own kind).
 */
export function nodeOfPick(
  engine: PluginContext,
  loci: Loci,
  isNode: (ref: Ref, kind: NodeKind) => boolean,
): { node: Ref; kind: NodeKind } | undefined {
  const kind = nodeKindOf(loci);
  if (!kind) return undefined;
  const data = dataOfLoci(loci);
  const cells = engine.state.data.cells;
  for (const cell of cells.values()) {
    if (cell.obj?.type.name !== RepresentationTypes[kind] || drawnBy(cell, kind) !== data) continue;
    for (let c: StateObjectCell | undefined = cell; c; ) {
      const ref: Ref = c.transform.ref;
      if (isNode(ref, kind)) return { node: ref, kind };
      const parent: Ref = c.transform.parent;
      c = parent === ref ? undefined : cells.get(parent);
    }
  }
  return undefined;
}

/** What a node draws now: a shape node's `Shape`, a volume's or a list's the first representation's source data. */
export function nodeData(engine: PluginContext, ref: Ref, kind: NodeKind): unknown {
  const cells = engine.state.data.cells;
  const cell = cells.get(ref);
  if (!cell?.obj) return undefined;
  if (cell.obj.type.name === RepresentationTypes[kind]) return drawnBy(cell, kind);
  const stack = [ref];
  const children = engine.state.data.tree.children;
  while (stack.length) {
    for (const child of children.get(stack.pop()!).values()) {
      const c = cells.get(child);
      if (c?.obj?.type.name === RepresentationTypes[kind]) {
        const d = drawnBy(c, kind);
        if (d) return d;
      }
      stack.push(child);
    }
  }
  return cell.obj.data;
}

/** An ordered set as ranges (`[from, to]` inclusive, a single index as itself). */
export function toRanges(set: OrderedSet<number>): IndexRanges {
  const out: (number | [number, number])[] = [];
  let start = -1;
  let last = -2;
  const close = () => {
    if (start < 0) return;
    out.push(start === last ? start : [start, last]);
  };
  OrderedSet.forEach(set, (v) => {
    if (v === last + 1) {
      last = v;
      return;
    }
    close();
    start = last = v;
  });
  close();
  return out;
}

/**
 * A pick as a node part at its finest (cells, segments, groups, particles, and their instances); a whole volume, an
 * isosurface or a whole shape picked: the whole node.
 */
export function partOfPick(node: Ref, loci: Loci): NodePart {
  switch (loci.kind) {
    case 'cell-loci': {
      const e = loci.elements[0];
      return e ? { node, cells: toRanges(e.indices), instances: toRanges(e.instances) } : { node };
    }
    case 'segment-loci': {
      const e = loci.elements[0];
      return e ? { node, segments: toRanges(e.segments), instances: toRanges(e.instances) } : { node };
    }
    case 'group-loci': {
      const instances = [...new Set(loci.groups.map((g) => g.instance))].sort((a, b) => a - b);
      const ids = loci.groups[0]?.ids;
      return ids ? { node, groups: toRanges(ids), instances: toRanges(OrderedSet.ofSortedArray(instances)) } : { node };
    }
    case 'particle-loci':
      return { node, particles: toRanges(loci.indices) };
    default:
      return { node };
  }
}

/** The kinds' chunk (`kinds.ts`), loaded at the first part past structures, once. */
let kindsChunk: Promise<typeof import('./kinds.js')> | undefined;
export function loadKinds(): Promise<typeof import('./kinds.js')> {
  kindsChunk ??= import('./kinds.js').catch((e) => {
    kindsChunk = undefined;
    throw e;
  });
  return kindsChunk;
}

/** Each kind's default level: its finest but structures' (the config's). */
export function defaultLevels(structure: Granularity): SelectionLevels {
  return { structure, volume: 'cell', shape: 'group', particles: 'particle' };
}

/** The levels of each kind, in the level menu's order. */
export const KindLevels: Readonly<Record<NodeKind, readonly NodeLevel[]>> = {
  volume: ['cell', 'segment', 'whole-volume'],
  shape: ['group', 'instance', 'whole-shape'],
  particles: ['particle', 'whole-list'],
};
