/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Sphere3D } from '@molstar/core/math/geometry/primitives/sphere3d';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { getWorkgroupSegments, WorkgroupSegmentAlone } from '../compute/cell-cull.js';
import { getCellClasses, getSceneGrid, isGridAlike, SceneCellClasses } from '../compute/scene-cells.js';

const dims = (grid: ReturnType<typeof getSceneGrid>, k: number) => [1, 2, 3].map((a) => grid.grids[k * 4 + a]);

describe('getSceneGrid', () => {
  it('spans the members bounds, a class per size, cells for the instances per cell', () => {
    const bounds = [
      Sphere3D.create(Vec3.create(0, 0, 0), 50),
      Sphere3D.create(Vec3.create(100, 0, 0), 50),
      // no instances: neither its bounds nor its class count
      Sphere3D.create(Vec3.create(1000, 0, 0), 50),
    ];
    const grid = getSceneGrid(bounds, [0.5, 20, 400], [1000, 10, 0], 1010, 10);
    expect(Array.from(grid.min.slice(0, 3))).toEqual([-50, -50, -50]);
    // the box 200 x 100 x 100 Å, 101 cells of 10 instances: a side of about 27 Å
    const side = 1 / grid.grids[0];
    expect(side).toBeCloseTo(Math.cbrt((200 * 100 * 100) / 101), 6);
    expect(dims(grid, 0)).toEqual([8, 4, 4]);
    // a diameter of 40 Å: the next class (cells of twice the side)
    expect(grid.classes[1]).toBe(1);
    expect(1 / grid.grids[4]).toBeCloseTo(side * 2, 6);
    expect(dims(grid, 1)).toEqual([4, 2, 2]);
    // past the largest class's side the largest; a class without instances no cells
    expect(grid.classes[2]).toBe(SceneCellClasses - 1);
    expect(dims(grid, 2)).toEqual([0, 0, 0]);
    expect(dims(grid, 3)).toEqual([0, 0, 0]);
    expect(Array.from(grid.firsts)).toEqual([0, 128, 144, 144]);
    expect(grid.cellCount).toBe(144);
  });

  it('grows the cells of a class past its most cells; no cells without instances', () => {
    const grid = getSceneGrid([Sphere3D.create(Vec3(), 1e4)], [0], [1e9], 1e9, 1);
    const [nx, ny, nz] = dims(grid, 0);
    expect(nx * ny * nz).toBeLessThanOrEqual(1 << 22);
    expect(nx * ny * nz).toBeGreaterThan((1 << 22) * 0.9);

    const empty = getSceneGrid([], [], [], 0, 32);
    expect(empty.cellCount).toBe(0);
    expect(Array.from(empty.min)).toEqual([0, 0, 0, 0]);
  });
});

describe('getWorkgroupSegments', () => {
  it("bounds the search for an instance's segment, past the segments of no instances", () => {
    // several segments a workgroup, one over several, none at the start, between and at the end
    const counts = [0, 3, 0, 0, 200, 1, 1, 0, 59, 64, 0, 5, 0];
    const instanceBases: number[] = [];
    const segmentOf: number[] = [];
    for (let s = 0; s < counts.length; ++s) {
      instanceBases.push(segmentOf.length);
      for (let i = 0; i < counts[s]; ++i) segmentOf.push(s);
    }
    const n = segmentOf.length;
    const deltas = Uint32Array.from(counts, (_, s) => s * 1000 - 7);
    const table = getWorkgroupSegments({ count: counts.length, instanceBases, instanceCounts: counts }, n, 64, deltas);
    expect(table.length % 4).toBe(0);
    let steps = 0;
    for (let i = 0; i < n; ++i) {
      // as `instance_segment_wgsl`
      const w = Math.floor(i / 64);
      let lo = table[w * 2] % WorkgroupSegmentAlone;
      const isAlone = lo !== table[w * 2];
      let hi = isAlone ? lo : table[w * 2 + 2] % WorkgroupSegmentAlone;
      for (; lo < hi; ++steps) {
        const mid = Math.floor((lo + hi + 1) / 2);
        if (instanceBases[mid] <= i) lo = mid;
        else hi = mid - 1;
      }
      expect(lo).toBe(segmentOf[i]);
      if (isAlone) expect(table[w * 2 + 1]).toBe(deltas[lo]);
    }
    // none in the workgroups of one segment, where a search over all segments takes four an instance
    expect(steps).toBeLessThan(1.5 * n);
    for (const w of [1, 2]) expect(table[w * 2] % WorkgroupSegmentAlone).toBe(4);
  });
});

describe('a grid for the members of others', () => {
  const at = (x: number, radius: number) => Sphere3D.create(Vec3.create(x, 0, 0), radius);
  const create = (x: number, radius: number) => getSceneGrid([at(x, radius)], [0.5], [1000], 1000, 10);

  it('has a class for each radius as its own do, of those it has', () => {
    const bounds = [at(0, 100), at(0, 100), at(0, 100)];
    const radii = [0.5, 20, 60];
    const grid = getSceneGrid(bounds, radii, [1000, 10, 10], 1020, 10);
    expect(Array.from(getCellClasses(grid, radii))).toEqual(Array.from(grid.classes));
    // only the first and the last class there: the larger for what the first is too small for
    const few = getSceneGrid(bounds.slice(1), [0.5, 60], [1000, 10], 1010, 10);
    const last = few.classes[1];
    expect(last).toBeGreaterThan(1);
    expect(Array.from(getCellClasses(few, [0.5, 30, 60, 1e4]))).toEqual([0, last, last, last]);
  });

  it('serves those of about its box', () => {
    const grid = create(0, 100);
    expect(isGridAlike(grid, create(0, 100))).toBe(true);
    expect(isGridAlike(grid, create(10, 100))).toBe(true);
    expect(isGridAlike(grid, create(0, 60))).toBe(true);
    expect(isGridAlike(grid, create(40, 100))).toBe(false);
    expect(isGridAlike(grid, create(0, 40))).toBe(false);
    expect(isGridAlike(create(0, 60), grid)).toBe(false);
  });
});
