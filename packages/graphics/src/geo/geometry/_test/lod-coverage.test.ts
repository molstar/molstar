/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { pcgHash } from '@molstar/core/data/util/hash-functions';
import { getLodPixelLevelsValue } from '../lod-levels.js';
import { estimateLayoutDimension } from '@molstar/model/model/particles/layout-dimension';
import { ParticleSites } from '@molstar/model/model/particles/particle-list';

// A sheet's coverage at its coarse levels: the share of its level-0 footprint (its spheres' discs seen face on) that
// the discs of a level's spheres (every stride-th, scaled) cover, on a CPU grid. By the sheet's dimension its strides
// leave no holes; by the compact chain's (d 3) they do.

const Side = 128;
const Spacing = 4;
const Radius = 3;
/** the grid's cell, Å */
const Cell = 0.5;

/** a sheet of `side`² sites `Spacing` apart in rows (its items' order), each jittered by up to `jitter` of a spacing */
function sheet(jitter: number, side = Side) {
  const n = side * side;
  const xy = new Float64Array(n * 2);
  for (let i = 0; i < n; ++i) {
    const j = (k: number) => jitter * Spacing * ((pcgHash(i * 2 + k) / 0x1_0000_0000) * 2 - 1);
    xy[i * 2] = (i % side) * Spacing + j(0);
    xy[i * 2 + 1] = Math.floor(i / side) * Spacing + j(1);
  }
  return { side, n, xy, getPosition: (i: number, out: Vec3) => Vec3.set(out, xy[i * 2], xy[i * 2 + 1], 0) };
}

/** the grid's cells covered by the discs of every `stride`-th site at `radius` */
function raster(side: number, xy: Float64Array, n: number, stride: number, radius: number) {
  const size = Math.ceil((side * Spacing + 2 * Spacing) / Cell);
  const grid = new Uint8Array(size * size);
  const offset = Spacing;
  const r2 = radius * radius;
  for (let i = 0; i < n; i += stride) {
    const x = xy[i * 2] + offset;
    const y = xy[i * 2 + 1] + offset;
    const x0 = Math.max(0, Math.floor((x - radius) / Cell));
    const x1 = Math.min(size - 1, Math.ceil((x + radius) / Cell));
    const y0 = Math.max(0, Math.floor((y - radius) / Cell));
    const y1 = Math.min(size - 1, Math.ceil((y + radius) / Cell));
    for (let gy = y0; gy <= y1; ++gy) {
      const dy = (gy + 0.5) * Cell - y;
      for (let gx = x0; gx <= x1; ++gx) {
        const dx = (gx + 0.5) * Cell - x;
        if (dx * dx + dy * dy <= r2) grid[gy * size + gx] = 1;
      }
    }
  }
  return grid;
}

/**
 * per level 1 to 3 the share of the level-0 footprint its discs cover, the sheet's levels by dimension `d` (the chain's
 * own scale biases: overcover 1, and strides by 10, the design's)
 */
function coverage(s: ReturnType<typeof sheet>, d: number, overcover = 1) {
  const levels = getLodPixelLevelsValue(s.n, 3, 1, Radius, 1, d, { strideStep: 10, overcover });
  const footprint = raster(s.side, s.xy, s.n, 1, Radius);
  let total = 0;
  for (let k = 0; k < footprint.length; ++k) total += footprint[k];
  const shares: number[] = [];
  for (let j = 1; j < 4; ++j) {
    const [, , , scale, stride] = levels[j];
    const level = raster(s.side, s.xy, s.n, stride, Radius * scale);
    let covered = 0;
    for (let k = 0; k < footprint.length; ++k) covered += footprint[k] & level[k];
    shares.push(covered / total);
  }
  return { strides: levels.slice(1).map((l) => l[4]), shares };
}

describe("a sheet's coarse levels cover its footprint", () => {
  it('a lattice sheet and a disordered one: at least 99 % at levels 1 to 3 by its dimension, not by the compact one', () => {
    for (const jitter of [0, 0.3]) {
      const s = sheet(jitter);
      const d = estimateLayoutDimension(s.n, s.getPosition);
      expect(d).toBe(2);
      const bySheet = coverage(s, d);
      expect(bySheet.strides).toEqual([5, 20, 100]);
      for (const share of bySheet.shares) expect(share).toBeGreaterThanOrEqual(0.99);
      // the old chain (d 3) on the sheet: holes at some level
      const byCompact = coverage(s, 3);
      expect(byCompact.strides).toEqual([10, 100, 1000]);
      expect(Math.min(...byCompact.shares)).toBeLessThan(0.99);
    }
  });
});

describe("a row lattice's coarse levels in the sites' spatial order", () => {
  it('rows a multiple of every stride: lines in the data order, its footprint covered in the spatial order', () => {
    // 100 a row: every 5th, 20th and 100th site of a row the same columns of every row
    for (const jitter of [0, 0.3]) {
      const s = sheet(jitter, 100);
      const positions = new Float32Array(s.n * 3);
      for (let i = 0; i < s.n; ++i) positions.set([s.xy[i * 2], s.xy[i * 2 + 1], 0], i * 3);
      const radii = new Float32Array(s.n).fill(Radius);
      const ordered = ParticleSites.inSpatialOrder({ count: s.n, positions, radii });
      const xy = new Float64Array(s.n * 2);
      for (let i = 0; i < s.n; ++i) xy.set([ordered.positions[i * 3], ordered.positions[i * 3 + 1]], i * 2);
      const spatial = coverage({ ...s, xy }, 2);
      expect(spatial.strides).toEqual([5, 20, 100]);
      // Morton order: a window of a stride's sites compact, its first not always central (level 1 92-93 %)
      const bounds = [0.92, 0.97, 0.99];
      spatial.shares.forEach((share, j) => expect(share).toBeGreaterThanOrEqual(bounds[j]));
      // the rows' order: a column every stride-th, lines (16-66 %)
      expect(Math.max(...coverage(s, 2).shares.slice(1))).toBeLessThan(0.5);
    }
  });
});

describe("a row lattice's coarse levels where many of its sites share a cell of the order's grid", () => {
  it('a site far off on x (a row a cell): its footprint covered, no columns', () => {
    const s = sheet(0, 100);
    const n = s.n + 1;
    const positions = new Float32Array(n * 3);
    for (let i = 0; i < s.n; ++i) positions.set([s.xy[i * 2], s.xy[i * 2 + 1], 0], i * 3);
    positions.set([1e6, 0, 0], s.n * 3);
    const ordered = ParticleSites.inSpatialOrder({ count: n, positions, radii: new Float32Array(n).fill(Radius) });
    // the lattice's sites as ordered, the far one left out
    const xy = new Float64Array(s.n * 2);
    for (let i = 0, k = 0; i < n; ++i) {
      if (ordered.positions[i * 3] > 1e5) continue;
      xy.set([ordered.positions[i * 3], ordered.positions[i * 3 + 1]], k++ * 2);
    }
    // a cell's sites scrambled: a sample spread as a random one is (holes, no lines)
    const { shares } = coverage({ ...s, xy }, 2);
    for (const share of shares) expect(share).toBeGreaterThanOrEqual(0.85);
  });
});
