/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Tensor } from '@molstar/core/math/linear-algebra';
import { OrderedSet } from '@molstar/core/data/int';
import { getBoundary } from '@molstar/core/math/geometry/boundary';
import { CubeEdges, CubeVertices } from '@molstar/core/math/geometry/marching-cubes/tables';
import { calcMolecularSurface } from '@molstar/core/math/geometry/molecular-surface';
import { FieldBricks } from '@molstar/core/math/geometry/field-bricks';
import type { FieldBricks as Bricks } from '@molstar/core/math/geometry/field-bricks';
import { RuntimeContext } from '@molstar/core/task';
import { computeMarchingCubesLines } from '@molstar/graphics/geo/util/marching-cubes/algorithm';
import { LineStride } from '@molstar/graphics/geo/geometry/lines/lines';
import { ContourTableStride, getContourTable } from '../compute.js';

function rng(seed: number) {
  let s = seed >>> 0;
  return () => {
    s = (Math.imul(s, 1664525) + 1013904223) >>> 0;
    return s / 4294967296;
  };
}

/** `n`³ values from `next`, x slowest (as the CPU surfaces' fields) */
function field(n: number, next: () => number) {
  const space = Tensor.Space([n, n, n], [0, 1, 2], Float32Array);
  const data = space.create();
  for (let i = 0; i < data.length; ++i) data[i] = next();
  return Tensor.create(space, data);
}

const key = (a: ArrayLike<number>, o: number) => `${a[o]},${a[o + 1]},${a[o + 2]}>${a[o + 4]},${a[o + 5]},${a[o + 6]}`;

/** The CPU wireframe's lines (`MarchingCubesLinesBuilder`), start and end, sorted */
async function cpuLines(scalarField: Tensor, isoLevel: number, bricks?: Bricks) {
  const lines = await computeMarchingCubesLines({ isoLevel, scalarField, bricks }).run();
  const data = lines.lineData.ref.value.array;
  const out: string[] = [];
  for (let i = 0; i < lines.lineCount; ++i) out.push(key(data, i * LineStride));
  return out.sort();
}

/**
 * The lines by the table as a kernel would draw them: per cell its case (a corner below the level sets its bit, as the
 * CPU's), the segments on its upper faces and, as the grid's first cell along an axis, on its lower face there; the
 * ends at the crossings interpolated as the CPU's (`interpolate`), swapped below level 0
 */
function tableLines(scalarField: Tensor, isoLevel: number, kept?: (x: number, y: number, z: number) => boolean) {
  const { counts, entries } = getContourTable();
  const { get } = scalarField.space;
  const data = scalarField.data;
  const [nx, ny, nz] = scalarField.space.dimensions;
  const out: string[] = [];
  const crossing = (i: number, j: number, k: number, e: number) => {
    const { a, b } = CubeEdges[e];
    const li = i + a.i,
      lj = j + a.j,
      lk = k + a.k;
    const hi = i + b.i,
      hj = j + b.j,
      hk = k + b.k;
    const v0 = get(data, li, lj, lk),
      v1 = get(data, hi, hj, hk);
    const t = (isoLevel - v0) / (v0 - v1);
    return [li + t * (li - hi), lj + t * (lj - hj), lk + t * (lk - hk)].map(Math.fround);
  };
  for (let k = 0; k < nz - 1; ++k) {
    for (let j = 0; j < ny - 1; ++j) {
      for (let i = 0; i < nx - 1; ++i) {
        if (kept && !CubeVertices.every((v) => kept(i + v.i, j + v.j, k + v.k))) continue;
        let c = 0;
        for (let v = 0; v < 8; ++v) {
          const { i: di, j: dj, k: dk } = CubeVertices[v];
          if (get(data, i + di, j + dj, k + dk) < isoLevel) c |= 1 << v;
        }
        const first = (i === 0 ? 1 : 0) | (j === 0 ? 2 : 0) | (k === 0 ? 4 : 0);
        for (let s = 0; s < counts[c]; ++s) {
          const w = entries[c * ContourTableStride + s];
          if (!((w >> 8) & (8 | first))) continue;
          let a = w & 15,
            b = (w >> 4) & 15;
          if (isoLevel < 0) [a, b] = [b, a];
          const p = crossing(i, j, k, a),
            q = crossing(i, j, k, b);
          out.push(key([...p, 0, ...q], 0));
        }
      }
    }
  }
  return out.sort();
}

describe('getContourTable', () => {
  it("holds the triangles' edges the lines builder keeps, with an upper face or a lower one each", () => {
    const { counts, entries } = getContourTable();
    expect(counts[0]).toBe(0);
    expect(counts[255]).toBe(0);
    for (let c = 0; c < 256; ++c) {
      expect(counts[c]).toBeLessThanOrEqual(15);
      for (let s = 0; s < counts[c]; ++s) {
        const mask = entries[c * ContourTableStride + s] >> 8;
        expect([1, 2, 4, 8]).toContain(mask);
      }
    }
  });

  it('draws the lines of every case of a single cell (first along every axis)', async () => {
    for (let c = 1; c < 255; ++c) {
      const space = Tensor.Space([2, 2, 2], [0, 1, 2], Float32Array);
      const data = space.create();
      CubeVertices.forEach((v, n) => space.set(data, v.i, v.j, v.k, c & (1 << n) ? 0.2 + 0.01 * n : 0.8 - 0.01 * n));
      const f = Tensor.create(space, data);
      expect(tableLines(f, 0.5)).toEqual(await cpuLines(f, 0.5));
    }
  });

  it("draws the CPU wireframe's lines of a random field, above and below level 0", async () => {
    const next = rng(11);
    const f = field(12, next);
    const lines = tableLines(f, 0.5);
    expect(lines.length).toBeGreaterThan(500);
    expect(lines).toEqual(await cpuLines(f, 0.5));

    // below 0 the winding is reversed, and with it which end starts a line
    const g = field(12, () => -next());
    expect(tableLines(g, -0.5)).toEqual(await cpuLines(g, -0.5));
  });

  it("draws the CPU wireframe's lines of a banded field over the cells within kept bricks", async () => {
    const next = rng(5);
    const n = 40;
    const x = new Float64Array(n),
      y = new Float64Array(n),
      z = new Float64Array(n);
    for (let i = 0; i < n; ++i) {
      x[i] = next() * 10;
      y[i] = next() * 10;
      z[i] = next() * 10;
    }
    const probeRadius = 1.4;
    const radius = new Float32Array(n).fill(1.7 + probeRadius);
    const id = Int32Array.from({ length: n }, (_, i) => i);
    const position = { indices: OrderedSet.ofBounds(0, n), x, y, z, id, radius };
    const boundary = getBoundary(position);
    const props = { probeRadius, resolution: 0.5 };
    const { field: f, bricks } = await calcMolecularSurface(
      RuntimeContext.Synchronous,
      position,
      boundary,
      1.7,
      boundary.box,
      props,
      { bricks: true },
    );
    const kept = (i: number, j: number, k: number) => FieldBricks.isKept(bricks!, i >> 3, j >> 3, k >> 3);
    const lines = tableLines(f, probeRadius, kept);
    expect(lines.length).toBeGreaterThan(500);
    expect(lines).toEqual(await cpuLines(f, probeRadius, bricks));
  });
});
