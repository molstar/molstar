/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Sphere3D } from '@molstar/core/math/geometry';
import { Mesh } from '../mesh.js';
import { MaxMeshLodLevels, getMeshFinestIndexCount, setMeshLodLevels } from '../mesh-levels.js';

/** `quads` unit quads along x at height `z`, of group `group` */
function strip(quads: number, z: number, group: number) {
  const vertices: number[] = [];
  const indices: number[] = [];
  for (let q = 0; q < quads; ++q) {
    const b = vertices.length / 3;
    vertices.push(q, 0, z, q + 1, 0, z, q + 1, 1, z, q, 1, z);
    indices.push(b, b + 1, b + 2, b, b + 2, b + 3);
  }
  const vertexCount = vertices.length / 3;
  const normals = new Float32Array(vertexCount * 3);
  for (let i = 0; i < vertexCount; ++i) normals[i * 3 + 2] = 1;
  return Mesh.create(
    new Float32Array(vertices),
    new Uint32Array(indices),
    normals,
    new Uint32Array(vertexCount).fill(group),
    vertexCount,
    indices.length / 3,
  );
}

describe("a mesh's levels of detail", () => {
  it('appends the coarser levels after the finest, each a range of the indices by its error', () => {
    const mesh = strip(4, 0, 7);
    const sphere = Sphere3D.clone(mesh.boundingSphere);
    setMeshLodLevels(mesh, [
      { mesh: strip(2, 1, 8), error: 1 },
      { mesh: strip(1, 2, 9), error: 4 },
    ]);
    expect([mesh.vertexCount, mesh.triangleCount]).toEqual([16 + 8 + 4, 8 + 4 + 2]);
    const levels = mesh.lodLevels.ref.value;
    // from where a pixel covers a level's error over the tolerance (2 pixels), a level's count and first index
    expect(levels.map((l) => [...l])).toEqual([
      [0, 0.5, 24, 1, 1, 0],
      [0.5, 2, 12, 1, 1, 24],
      [2, Infinity, 6, 1, 1, 36],
    ]);
    expect([levels.pixelSize, levels.ranges]).toEqual([2, true]);
    expect(getMeshFinestIndexCount(mesh)).toBe(24);
    // a level's indices its own vertices', after the ones before
    const ib = mesh.indexBuffer.ref.value;
    expect(Array.from(ib.subarray(24, 30))).toEqual([16, 17, 18, 16, 18, 19]);
    expect(Array.from(ib.subarray(36, 42))).toEqual([24, 25, 26, 24, 26, 27]);
    expect(mesh.vertexBuffer.ref.value[16 * 3 + 2]).toBe(1);
    expect(mesh.normalBuffer.ref.value[24 * 3 + 2]).toBe(1);
    expect([mesh.groupBuffer.ref.value[0], mesh.groupBuffer.ref.value[16], mesh.groupBuffer.ref.value[24]]).toEqual([
      7, 8, 9,
    ]);
    // the finest's bounds, not all levels'
    expect(Sphere3D.equals(mesh.boundingSphere, sphere)).toBe(true);
  });

  it('draws the level before for one of no fewer triangles, the ranges those of the errors still', () => {
    const mesh = strip(2, 0, 0);
    setMeshLodLevels(mesh, [
      { mesh: strip(2, 0, 0), error: 1 },
      { mesh: strip(1, 0, 0), error: 4 },
    ]);
    expect(mesh.lodLevels.ref.value.map((l) => [...l])).toEqual([
      [0, 0.5, 12, 1, 1, 0],
      [0.5, 2, 12, 1, 1, 0],
      [2, Infinity, 6, 1, 1, 12],
    ]);
    expect(mesh.triangleCount).toBe(4 + 2);
  });

  it('keeps as many levels as the cullers have, and none where its buffers are set anew', () => {
    const mesh = strip(8, 0, 0);
    setMeshLodLevels(
      mesh,
      [4, 3, 2, 1].map((quads, i) => ({ mesh: strip(quads, 0, 0), error: i + 1 })),
    );
    expect(mesh.lodLevels.ref.value.length).toBe(MaxMeshLodLevels);
    const fresh = strip(1, 0, 0);
    Mesh.create(
      fresh.vertexBuffer.ref.value,
      fresh.indexBuffer.ref.value,
      fresh.normalBuffer.ref.value,
      fresh.groupBuffer.ref.value,
      4,
      2,
      mesh,
    );
    expect(mesh.lodLevels.ref.value.length).toBe(0);
    expect(getMeshFinestIndexCount(mesh)).toBe(6);
    setMeshLodLevels(mesh, [{ mesh: strip(1, 0, 0), error: 1 }]);
    expect(mesh.lodLevels.ref.value.length).toBe(2);
    setMeshLodLevels(mesh, []);
    expect(mesh.lodLevels.ref.value.length).toBe(0);
  });
});
