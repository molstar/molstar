/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import type { StateObjectCell, StateTransformer } from '@molstar/core/state';
import type { PluginContext } from '@molstar/engine/context';
import {
  getTransformFromParams,
  type TransformParam,
  transformParamsNeedCentroid,
} from '@molstar/engine/state/transforms/helpers';
import { TransformStructureConformation } from '@molstar/engine/state/transforms/structure/hierarchy';
import type { Loci } from '@molstar/model/model/loci';
import { type Structure, StructureElement } from '@molstar/model/model/structure';
import type { Ref } from '../models/scene-types.js';

/**
 * Where what hangs from a structure is: under its last decorator (a conformation transform, inserted the first time it
 * is moved, takes the structure's children under it), else the structure itself. Components, streamed density and
 * whatever else moves with the structure are made and found there.
 */
export function decoratedParent(engine: PluginContext, structure: Ref): Ref {
  const state = engine.state.data;
  let ref = structure;
  for (;;) {
    const children = state.tree.children.get(ref);
    let next: Ref | undefined;
    if (children) {
      for (const c of children.values()) {
        if (state.cells.get(c)?.transform.transformer.definition.isDecorator) next = c;
      }
    }
    if (!next) return ref;
    ref = next;
  }
}

/**
 * Atoms where they are drawn: a target's are the loaded structure's, before what moved it (a move, a superposition).
 * What is placed from their coordinates (a frame, a cut) reads them here, as the engine's own focus does.
 */
export function placedLoci<T extends Loci>(engine: PluginContext, loci: T): T | StructureElement.Loci {
  if (!StructureElement.Loci.is(loci)) return loci;
  const placed = engine.helpers.substructureParent.get(loci.structure)?.obj?.data;
  return placed ? StructureElement.Loci.remap(loci, placed) : loci;
}

/** A kind of node placed by transform decorators: which, and the center a turn "about the centroid" takes of its data. */
export interface PlacedKind {
  readonly transformer: StateTransformer;
  centroidOf(data: never): Vec3;
}
/** A structure node: a structure or a component (v5's conformation transform). */
export const PlacedStructure: PlacedKind = {
  transformer: TransformStructureConformation,
  centroidOf: (s: Structure) => s.boundary.sphere.center,
};

/** Whether a MolViewSpec document made the cell, read as a file (`!mvs:`) or kept as an app's (`!mvs-document:`). */
const isOfDocument = (ref: Ref) => ref.startsWith('!mvs:') || ref.startsWith('!mvs-document:');

export interface NodePlacement {
  /** Where the node is: all its transforms, one after the other. */
  readonly matrix: Mat4;
  /** Where it was loaded: the transforms of the document it is of; the identity (the file's coordinates) without one. */
  readonly loaded: Mat4;
  /** The transforms that are not a document's, the last one last: a move's or a superposition's. */
  readonly own: readonly StateObjectCell[];
  /** The last transform, anyone's. */
  readonly last: StateObjectCell | undefined;
}

/**
 * Where a node is (plugin › Tools › Move, Placement), read from every transform between it and its children, whatever
 * other decorators stand between them. A document writes one cell per `transform`; a turn may be given as components,
 * about a point or the centroid of what it turns.
 */
export function placementOfNode(engine: PluginContext, ref: Ref, kind: PlacedKind = PlacedStructure): NodePlacement {
  const { cells, tree } = engine.state.data;
  const matrix = Mat4.identity();
  const loaded = Mat4.identity();
  const own: StateObjectCell[] = [];
  let last: StateObjectCell | undefined;
  let at = ref;
  for (;;) {
    let next: StateObjectCell | undefined;
    for (const c of tree.children.get(at)?.values() ?? []) {
      const cell = cells.get(c);
      if (cell?.transform.transformer.definition.isDecorator) next = cell;
    }
    if (!next) return { matrix, loaded, own, last };
    if (next.transform.transformer === kind.transformer) {
      const t = (next.transform.params as { transform: TransformParam }).transform;
      const centroid = (under: Ref) => {
        const data = transformParamsNeedCentroid(t) ? cells.get(under)?.obj?.data : undefined;
        return data ? kind.centroidOf(data as never) : Vec3.zero();
      };
      const now = getTransformFromParams(t, centroid(at));
      Mat4.mul(matrix, now, matrix);
      if (isOfDocument(next.transform.ref)) {
        // (a move under the document's transform is not of where it was loaded: the center without it)
        const center = own.length ? Vec3.transformMat4(Vec3(), centroid(ref), loaded) : undefined;
        Mat4.mul(loaded, center ? getTransformFromParams(t, center) : now, loaded);
      } else own.push(next);
      last = next;
    }
    at = next.transform.ref;
  }
}

/** Closer than this, two matrices are one: what composing and taking apart a placement leaves. */
const SamePlace = 1e-9;

/**
 * Writes where a node is into `b`: the document's transforms stay as they are, and what is moved from there is one
 * transform after them, so putting it back is that one at the identity. `tags`: the transform's from its tags now (a
 * superposition's record). Whether anything was written.
 */
export function writePlacement(
  b: ReturnType<PluginContext['build']>,
  engine: PluginContext,
  ref: Ref,
  matrix: Mat4 | 'loaded',
  options: { kind?: PlacedKind; tags?: (now: readonly string[]) => string[] } = {},
): boolean {
  const { kind = PlacedStructure, tags } = options;
  const { matrix: now, loaded, own, last } = placementOfNode(engine, ref, kind);
  const to = matrix === 'loaded' ? loaded : matrix;
  if (!tags && Mat4.areEqual(to, now, SamePlace)) return false;
  const paramsOf = (data: Mat4) => ({ transform: { name: 'matrix' as const, params: { data, transpose: false } } });
  let by = Mat4.identity();
  if (!Mat4.areEqual(to, loaded, SamePlace)) {
    if (Mat4.isIdentity(loaded)) by = Mat4.clone(to);
    else Mat4.mul(by, to, Mat4.invert(Mat4(), loaded));
  }
  const mine = own.at(-1);
  // (one under a document's transform is from before the document said it: its part is in the one after)
  const isLast = !!mine && mine === last;
  for (const cell of own) {
    if (!isLast || cell !== mine) b.to(cell.transform.ref).update(paramsOf(Mat4.identity()) as never);
  }
  if (isLast) {
    b.to(mine.transform.ref).update(paramsOf(by) as never);
    if (tags) b.currentTree.setTags(mine.transform.ref, tags(mine.transform.tags ?? []));
  } else if (!Mat4.isIdentity(by) || tags?.([]).length) {
    b.to(last?.transform.ref ?? ref).insert(kind.transformer, paramsOf(by) as never, { tags: tags?.([]) });
  }
  return true;
}

/** Places a node: at `matrix` from the file's coordinates, or back where it was loaded. Whether anything changed. */
export async function setPlacement(
  engine: PluginContext,
  ref: Ref,
  matrix: Mat4 | 'loaded',
  kind?: PlacedKind,
): Promise<boolean> {
  const b = engine.build();
  if (!writePlacement(b, engine, ref, matrix, { kind })) return false;
  await b.commit();
  return true;
}
