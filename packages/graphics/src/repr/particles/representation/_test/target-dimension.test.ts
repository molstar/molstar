/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { ParticleSites } from '@molstar/model/model/particles/particle-list';
import type { Spheres } from '@molstar/graphics/geo/geometry/spheres/spheres';
import { LodView, type LodLevelsValue } from '@molstar/graphics/gl/renderable';
import { getMergeLodKey } from '@molstar/graphics/gl/renderable/merge-lod-key';
import { ValueCell } from '@molstar/core/util/value-cell';
import { createSitesTargetGeometry } from '../target/sites.js';
import { getSitesDimension } from '../target/dimension.js';

// A sheet and a compact target in one store: their spheres' levels on the same ranges (one object, one cull), each
// member's strides and scales by its own layout's dimension.

const theme = { color: {} as any, size: { granularity: 'group', props: { scale: 1 }, size: () => 1 } as any } as any;
const graphics = { capabilities: { fragDepth: true } } as any;
const props = { type: 'spacefill', sizeFactor: 1, detail: 1, tryUseImpostor: true } as any;

/** quantized sites on a lattice `nx` by `ny` by `nz`, 4 Å apart */
function lattice(nx: number, ny: number, nz: number): ParticleSites {
  const n = nx * ny * nz;
  const data = new Int16Array(n * 4);
  for (let i = 0; i < n; ++i) {
    data.set([(i % nx) * 40, (Math.floor(i / nx) % ny) * 40, Math.floor(i / (nx * ny)) * 40, 0], i * 4);
  }
  return ParticleSites.ofQuantized(n, { data, origin: Vec3(), scale: 0.1, typeRadii: Float32Array.of(2) });
}

function levelsOf(sites: ParticleSites) {
  const spheres = createSitesTargetGeometry(sites, theme, props, graphics) as Spheres;
  // strides by 10 (the design's table)
  spheres.shaderData.update({ lodPixelSize: 3, sizeFactor: 1, lodStrideStep: 10 });
  return spheres.shaderData.lodLevels.ref.value as LodLevelsValue & { base?: number; dimension?: number };
}

describe('a member of a store: its strides by its own dimension on the shared ranges', () => {
  // rows of 203: every 10th site (coarse sites) a lattice sheared by 3 a row, not lines 40 Å apart
  const sheet = lattice(203, 197, 1);
  const cube = lattice(40, 40, 40);

  it('a sheet and a compact target: other strides at each level, each its own ranges, one object', () => {
    expect(Math.abs(getSitesDimension(sheet) - 2)).toBeLessThanOrEqual(0.2);
    expect(Math.abs(getSitesDimension(cube) - 3)).toBeLessThanOrEqual(0.2);
    // the sites' own (the data's) wins over the estimate, clamped
    expect(getSitesDimension({ ...cube, dimension: 1 })).toBe(1);
    expect(getSitesDimension({ ...cube, dimension: 5 })).toBe(3);

    const s = levelsOf(sheet);
    const c = levelsOf(cube);
    // levels 1 to 3: the sheet's strides 5, 20, 100, the compact target's 10, 100, 1000
    expect(s.map((l) => l[4])).toEqual([1, 5, 20, 100]);
    expect(c.map((l) => l[4])).toEqual([1, 10, 100, 1000]);
    // their counts (6 an item) by them
    expect(s.map((l) => l[2])).toEqual([1, 5, 20, 100].map((k) => Math.ceil(sheet.count / k) * 6));
    expect(c.map((l) => l[2])).toEqual([1, 10, 100, 1000].map((k) => Math.ceil(64_000 / k) * 6));
    // the sheet's spheres scaled by the square root of its stride, the compact one's by the cube root (and overcover)
    expect(s[1][3]).toBeCloseTo(Math.sqrt(5), 1);
    expect(c[1][3]).toBeCloseTo(Math.cbrt(10), 6);

    // one object: each member's ranges its own (the segment data's), not part of what a merge compares; just past a
    // sheet's level start the sheet at that level, the compact target (its spheres larger at a level) at it or finer
    expect(getMergeLodKey(ValueCell.create(s))).toBe(getMergeLodKey(ValueCell.create(c)));
    const view = { depthScale: 0.01, pixelSize: 0 };
    const range: number[] = [];
    for (let j = 1; j < 4; ++j) {
      const [min] = LodView.getRange(s, j, view, range);
      const distance = min * 1.01;
      const levelAt = (v: LodLevelsValue) =>
        v.findIndex((_, k) => {
          const [a, b] = LodView.getRange(v, k, view, range);
          return distance >= a && distance < b;
        });
      expect(levelAt(s)).toBe(j);
      expect(levelAt(c)).toBeLessThanOrEqual(j);
      expect(s[j][4]).toBeLessThan(c[j][4]);
    }
  });

  it("a coarse read of a sheet: the whole's dimension, estimated before it is coarsened", () => {
    // 5,000 sites in rows of 100: every 10th site 500 of them (under the estimate's least count) in lines 40 Å apart
    const small = lattice(100, 50, 1);
    expect(Math.abs(getSitesDimension(small) - 2)).toBeLessThanOrEqual(0.2);
    const coarse = ParticleSites.coarsen(small, 10);
    expect(coarse.count).toBe(500);
    expect(getSitesDimension(coarse)).toBe(getSitesDimension(small));
    // a lattice whose rows are a multiple of the stride: its coarse sites are lines, the whole a sheet
    const rows = lattice(200, 200, 1);
    expect(getSitesDimension(ParticleSites.coarsen(rows, 10))).toBe(getSitesDimension(rows));
    expect(levelsOf(ParticleSites.coarsen(rows, 10)).dimension).toBe(getSitesDimension(rows));
  });

  it("coarse sites of a sheet (every 10th): each level the sheet's stride of the whole", () => {
    const coarse = ParticleSites.coarsen(sheet, 10);
    const v = levelsOf(coarse);
    expect(v.base).toBe(10);
    // the sheet's 5, 20, 100 of the whole: level 1 finer than the base (every coarse site), then every 2nd and 10th
    expect(v.map((l) => l[4])).toEqual([1, 1, 2, 10]);
    expect(Math.abs((v.dimension ?? 3) - 2)).toBeLessThanOrEqual(0.2);
  });
});
