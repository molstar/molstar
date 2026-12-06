/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Tensor } from '@molstar/core/math/linear-algebra';
import { RuntimeContext } from '@molstar/core/task';
import {
  computeMarchingCubes,
  getMarchingCubesInputParams,
  getMarchingCubesVertexChunkSize,
  type MarchingCubesBuilder,
} from '../algorithm.js';
import { estimateIsosurfaceVertexCount } from '../estimate.js';

/** A density falling off from the grid center, `n` minus the distance: a sphere of radius `r` at iso value `n - r` */
function sphereField(n: number) {
  const values = new Float32Array(n * n * n);
  const c = (n - 1) / 2;
  for (let z = 0; z < n; ++z) {
    for (let y = 0; y < n; ++y) {
      for (let x = 0; x < n; ++x) values[x + y * n + z * n * n] = n - Math.hypot(x - c, y - c, z - c);
    }
  }
  // x fastest
  return { values, scalarField: Tensor.create(Tensor.Space([n, n, n], [2, 1, 0], Float32Array), Tensor.Data1(values)) };
}

/** Plain arrays: what a builder of core gets, without a geometry */
function arraysBuilder(): MarchingCubesBuilder<{
  vertices: number[];
  normals: number[];
  groups: number[];
  triangles: number[];
}> {
  const vertices: number[] = [];
  const normals: number[] = [];
  const groups: number[] = [];
  const triangles: number[] = [];
  return {
    addVertex: (x, y, z) => {
      vertices.push(x, y, z);
      return vertices.length / 3 - 1;
    },
    addNormal: (x, y, z) => {
      normals.push(x, y, z);
    },
    addGroup: (g) => {
      groups.push(g);
    },
    addTriangle: (vertList, a, b, c) => {
      const i = vertList[a];
      const j = vertList[b];
      const k = vertList[c];
      if (i >= 0 && j >= 0 && k >= 0) triangles.push(i, j, k);
    },
    get: () => ({ vertices, normals, groups, triangles }),
  };
}

describe('marching cubes', () => {
  it('makes a closed sphere through any builder: vertices on the iso level, every edge shared by two triangles', async () => {
    const n = 12;
    const radius = 4;
    const { values, scalarField } = sphereField(n);
    const params = getMarchingCubesInputParams({ isoLevel: n - radius, scalarField });
    const { vertices, normals, triangles } = await computeMarchingCubes(
      RuntimeContext.Synchronous,
      arraysBuilder(),
      params,
    );

    const vertexCount = vertices.length / 3;
    expect(vertexCount).toBeGreaterThan(0);
    expect(normals.length).toBe(vertices.length);
    // the vertices interpolated on the cells' edges: about the radius from the center
    const c = (n - 1) / 2;
    for (let i = 0; i < vertexCount; ++i) {
      const d = Math.hypot(vertices[i * 3] - c, vertices[i * 3 + 1] - c, vertices[i * 3 + 2] - c);
      expect(Math.abs(d - radius)).toBeLessThan(0.1);
    }
    // closed: each undirected edge in exactly two triangles
    const edges = new Map<string, number>();
    for (let t = 0; t < triangles.length; t += 3) {
      for (const [a, b] of [
        [triangles[t], triangles[t + 1]],
        [triangles[t + 1], triangles[t + 2]],
        [triangles[t + 2], triangles[t]],
      ]) {
        const key = a < b ? `${a}-${b}` : `${b}-${a}`;
        edges.set(key, (edges.get(key) ?? 0) + 1);
      }
    }
    expect([...edges.values()].every((count) => count === 2)).toBe(true);
    // as the estimate of the compute extraction counts them (three per triangle, exact at this size)
    expect(triangles.length).toBe(estimateIsosurfaceVertexCount(values, [n, n, n], [1, n, n * n], n - radius));
  });

  it("gives a vertex the id of its edge's nearer end, the other's where that has none", async () => {
    const n = 12;
    const { scalarField } = sphereField(n);
    // the point's index, x fastest; none (-1) at odd x
    const ids = Int32Array.from({ length: n * n * n }, (_, i) => ((i % n) % 2 ? -1 : i));
    const idField = Tensor.create(Tensor.Space([n, n, n], [2, 1, 0], Int32Array), Tensor.Data1(ids));
    for (const isoLevel of [n - 4.3, n - 3.6]) {
      const params = getMarchingCubesInputParams({ isoLevel, scalarField, idField });
      const { vertices, groups } = await computeMarchingCubes(RuntimeContext.Synchronous, arraysBuilder(), params);
      expect(groups.length).toBeGreaterThan(0);
      let lower = 0,
        upper = 0,
        wrong = 0;
      for (let v = 0; v < groups.length; ++v) {
        // on an edge: the nearer end the rounded position, the farther one off by one along the edge's axis
        const p = [0, 1, 2].map((k) => vertices[v * 3 + k]);
        const near = p.map(Math.round);
        const axis = p.findIndex((x) => !Number.isInteger(x));
        const far = near.slice();
        far[axis] += p[axis] > near[axis] ? 1 : -1;
        const id = (q: number[]) => ids[q[0] + q[1] * n + q[2] * n * n];
        const expected = id(near) >= 0 ? id(near) : id(far);
        if (groups[v] !== expected) ++wrong;
        else if (near[axis] > Math.min(near[axis], far[axis])) ++upper;
        else ++lower;
      }
      expect(wrong).toBe(0);
      // both ends taken
      expect(lower).toBeGreaterThan(0);
      expect(upper).toBeGreaterThan(0);
    }
  });

  it("sizes a builder's chunks by a banded field's kept bricks, small for a small surface", () => {
    const n = 256;
    const scalarField = Tensor.create(
      Tensor.Space([n, n, n], [2, 1, 0], Float32Array),
      Tensor.Data1(new Float32Array(1)),
    );
    const dense = getMarchingCubesInputParams({ isoLevel: 0, scalarField });
    expect(getMarchingCubesVertexChunkSize(dense)).toBe(262144);
    // an extended chain's few bricks in a large box: the surface only in them
    const table = new Int32Array(32 * 32 * 32).fill(-1);
    const banded = { ...dense, bricks: { dim: [32, 32, 32], table, count: 40 } };
    expect(getMarchingCubesVertexChunkSize(banded)).toBe((40 * 512) / 32);
    // a small unit's chunks small
    const small = Tensor.create(Tensor.Space([6, 6, 6], [2, 1, 0], Float32Array), Tensor.Data1(new Float32Array(1)));
    expect(getMarchingCubesVertexChunkSize(getMarchingCubesInputParams({ isoLevel: 0, scalarField: small }))).toBe(128);
  });
});
