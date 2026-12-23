/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Sphere3D } from '@molstar/core/math/geometry';
import { Mesh } from '../mesh.js';
import { cutMeshLodLevels, MaxMeshLodLevels, getMeshFinestIndexCount, setMeshLodLevels } from '../mesh-levels.js';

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
    const mesh = strip(16, 0, 0);
    // one more coarser level than the cullers have: the last one left out
    setMeshLodLevels(
      mesh,
      [12, 10, 8, 6, 4, 3, 2, 1].map((quads, i) => ({ mesh: strip(quads, 0, 0), error: i + 1 })),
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

  it('cuts the finer levels off as made from a coarser one, the finer ones stood for', () => {
    const arrays = (m: Mesh) => ({
      vertices: Array.from(m.vertexBuffer.ref.value.subarray(0, m.vertexCount * 3)),
      normals: Array.from(m.normalBuffer.ref.value.subarray(0, m.vertexCount * 3)),
      groups: Array.from(m.groupBuffer.ref.value.subarray(0, m.vertexCount)),
      indices: Array.from(m.indexBuffer.ref.value.subarray(0, m.triangleCount * 3)),
      levels: m.lodLevels.ref.value.map((l) => [...l]),
      pixelSize: m.lodLevels.ref.value.pixelSize,
      fade: m.lodLevels.ref.value.fade,
    });
    const errors = [1, 4, 6];
    const surfaces = () => [strip(4, 0, 7), strip(2, 1, 8), strip(1, 2, 9), strip(1, 3, 10)];
    const whole = () => {
      const [finest, ...coarser] = surfaces();
      return setMeshLodLevels(
        finest,
        coarser.map((mesh, j) => ({ mesh, error: errors[j], flat: j === 1 })),
      );
    };
    for (const level of [1, 2]) {
      const mesh = whole();
      const sphere = Sphere3D.clone(mesh.boundingSphere);
      expect(cutMeshLodLevels(mesh, level)).toBe(true);
      const s = surfaces();
      const made = setMeshLodLevels(
        s[level],
        s.slice(level + 1).map((m, j) => ({ mesh: m, error: errors[level + j], flat: level + j === 1 })),
        undefined,
        undefined,
        errors.slice(0, level),
        level === 2,
      );
      expect(arrays(mesh)).toEqual(arrays(made));
      expect(Sphere3D.equals(mesh.boundingSphere, sphere)).toBe(true);
    }
    // no such level: nothing cut
    const mesh = whole();
    expect(cutMeshLodLevels(mesh, 4)).toBe(false);
    expect(cutMeshLodLevels(mesh, 0)).toBe(false);
    expect(cutMeshLodLevels(strip(1, 0, 0), 1)).toBe(false);
    // the last level the one before's (no fewer triangles): not appended
    expect(mesh.triangleCount).toBe(8 + 4 + 2);
  });
});
