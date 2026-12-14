/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Sphere3D } from '@molstar/core/math/geometry';
import { ValueCell } from '@molstar/core/util';
import type { LodLevelsValue } from '../lod-levels.js';
import { Mesh } from './mesh.js';

// A mesh's levels of detail (`Mesh.lodLevels`): coarser surfaces of the same shape, each level's vertices and indices
// after the finest's in the same buffers, a level a range of the indices. What draws it picks a range by the Å a pixel
// covers at an instance (the CPU culling's lists, the GPU cullers' records). Why in one mesh: a level then costs no
// object, no instance data and no cull of its own, a draw record alone.

/**
 * A coarser level of a mesh: its surface (its groups the finest's: what is picked, marked and colored by) and how far
 * it is off the finest's at most, in Å
 */
export type MeshLodLevel = {
  /** none: the level before's surface, in this level's range too (meshes of the same ranges merge) */
  readonly mesh?: Mesh;
  readonly error: number;
  /**
   * its surface is flat pieces with a front face on either side (a ribbon: two strips back to back): its back faces
   * are not drawn, which a double sided mesh (nothing culled) shows in the interior color otherwise (its level's scale
   * below 0)
   */
  readonly flat?: boolean;
};

/** The pixels a level's surface is off the finest's at most where it is drawn */
export const MeshLodTolerance = 2;

/**
 * The share of a boundary's distance before it over which an instance fades from a level to the next
 * (`LodLevelsValue.fade`)
 */
export const MeshLodFade = 0.1;

/** The levels of a mesh at most, the finest with them (the cullers' levels: `MaxCullLevels`) */
export const MaxMeshLodLevels = 4;

/**
 * `mesh` with the coarser levels `coarser` (finer first, at most `MaxMeshLodLevels` less one): their vertices, normals
 * and groups appended as they are, their indices after the finest's, and `mesh.lodLevels` their ranges. Level `j` is
 * drawn from where a pixel covers its error over `tolerance` in Å (the level before's to there), so the ranges are the
 * errors' alone: meshes of the same errors merge whatever their sizes (`getMergeLodKey`). A level of no fewer
 * triangles than the one before's is that one's range. An instance fades to the next level over `fade` of a boundary's
 * distance before it (0: switches at it). The mesh's bounding sphere is kept. None with `coarser` empty.
 *
 * `standsFor`: `mesh` is not the finest level but a coarser one, the errors of the levels up to it (finer first, its own
 * last) whose surfaces are not made: it is drawn in their ranges too, and the ranges are as with every level made (the
 * levels of a mesh are made late without another merge key)
 */
export function setMeshLodLevels(
  mesh: Mesh,
  coarser: readonly MeshLodLevel[],
  tolerance = MeshLodTolerance,
  fade = MeshLodFade,
  standsFor: readonly number[] = [],
  /** `mesh` itself is of flat pieces (`MeshLodLevel.flat`): a coarser level standing for the finer ones */
  flat = false,
) {
  const sphere = Sphere3D.clone(mesh.boundingSphere);
  const baseVertices = mesh.vertexCount;
  const baseIndices = mesh.triangleCount * 3;
  const stood = Math.min(standsFor.length, MaxMeshLodLevels - 1);
  const count = Math.min(coarser.length, MaxMeshLodLevels - 1 - stood);
  if (count + stood === 0) {
    if (mesh.lodLevels.ref.value.length > 0) ValueCell.update(mesh.lodLevels, [] as LodLevelsValue);
    return mesh;
  }

  type Range = { first: number; count: number; source?: Mesh; vertexOffset: number; flat: boolean };
  const ranges: Range[] = [{ first: 0, count: baseIndices, vertexOffset: 0, flat }];
  for (let j = 0; j < stood; ++j) ranges.push(ranges[0]);
  let vertexCount = baseVertices;
  let indexCount = baseIndices;
  for (let j = 0; j < count; ++j) {
    const last = ranges[ranges.length - 1];
    const source = coarser[j].mesh;
    const indices = source ? source.triangleCount * 3 : 0;
    if (!source || indices >= last.count) {
      ranges.push(last);
      continue;
    }
    ranges.push({ first: indexCount, count: indices, source, vertexOffset: vertexCount, flat: !!coarser[j].flat });
    vertexCount += source.vertexCount;
    indexCount += indices;
  }

  if (vertexCount > baseVertices) {
    const vertices = new Float32Array(vertexCount * 3);
    const normals = new Float32Array(vertexCount * 3);
    const groups = new Uint32Array(vertexCount);
    const indices = new Uint32Array(indexCount);
    vertices.set(mesh.vertexBuffer.ref.value.subarray(0, baseVertices * 3));
    normals.set(mesh.normalBuffer.ref.value.subarray(0, baseVertices * 3));
    groups.set(mesh.groupBuffer.ref.value.subarray(0, baseVertices));
    indices.set(mesh.indexBuffer.ref.value.subarray(0, baseIndices));
    // a range once (repeated for a level that is the one before's)
    for (const r of new Set(ranges)) {
      const s = r.source;
      if (!s) continue;
      vertices.set(s.vertexBuffer.ref.value.subarray(0, s.vertexCount * 3), r.vertexOffset * 3);
      normals.set(s.normalBuffer.ref.value.subarray(0, s.vertexCount * 3), r.vertexOffset * 3);
      groups.set(s.groupBuffer.ref.value.subarray(0, s.vertexCount), r.vertexOffset);
      const ib = s.indexBuffer.ref.value;
      for (let i = 0; i < r.count; ++i) indices[r.first + i] = ib[i] + r.vertexOffset;
    }
    const varyingGroup = mesh.varyingGroup.ref.value || coarser.some((l) => l.mesh?.varyingGroup.ref.value);
    Mesh.create(vertices, indices, normals, groups, vertexCount, indexCount / 3, mesh);
    ValueCell.updateIfChanged(mesh.varyingGroup, varyingGroup);
    mesh.setBoundingSphere(sphere);
  }

  // by size on screen (`pixelSize` above 0): a level's range in the Å a pixel covers
  const boundary = (j: number) => (j <= stood ? standsFor[j - 1] : coarser[j - 1 - stood].error) / tolerance;
  const value = ranges.map((r, j): LodLevelsValue[0] => [
    j === 0 ? 0 : boundary(j),
    j === ranges.length - 1 ? Infinity : boundary(j + 1),
    r.count,
    r.flat ? -1 : 1,
    1,
    r.first,
  ]);
  ValueCell.update(
    mesh.lodLevels,
    Object.assign(value, { pixelSize: tolerance, ranges: true, fade }) as LodLevelsValue,
  );
  return mesh;
}

/** The indices of `mesh`'s finest level: all of them without levels */
export function getMeshFinestIndexCount(mesh: Mesh) {
  const levels = mesh.lodLevels.ref.value;
  return levels.length > 0 && levels.ranges ? levels[0][2] : mesh.triangleCount * 3;
}
