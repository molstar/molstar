/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { pcgHash } from '@molstar/core/data/util/hash-functions';
import {
  DimensionMaxResidual,
  DimensionQueryCount,
  DimensionSampleSize,
  estimateLayoutDimension,
} from '../layout-dimension.js';

/** a hashed number in [-1, 1) */
const jitter = (i: number) => (pcgHash(i) / 0x1_0000_0000) * 2 - 1;

function ofArray(xyz: Float64Array) {
  return (i: number, out: Vec3) => Vec3.set(out, xyz[i * 3], xyz[i * 3 + 1], xyz[i * 3 + 2]);
}

/** a lattice `nx` by `ny` by `nz`, spacing 1, row by row; `amount` a jitter of each coordinate (0.5 a half spacing) */
function lattice(nx: number, ny: number, nz: number, amount = 0) {
  const xyz = new Float64Array(nx * ny * nz * 3);
  let i = 0;
  for (let z = 0; z < nz; ++z) {
    for (let y = 0; y < ny; ++y) {
      for (let x = 0; x < nx; ++x, ++i) {
        xyz[i * 3] = x + amount * jitter(i * 3);
        xyz[i * 3 + 1] = y + amount * jitter(i * 3 + 1);
        xyz[i * 3 + 2] = z + amount * jitter(i * 3 + 2);
      }
    }
  }
  return { count: nx * ny * nz, getPosition: ofArray(xyz) };
}

/** `count` points on a sphere of radius `radius`, about evenly (a Fibonacci sphere) */
function shell(count: number, radius: number) {
  const xyz = new Float64Array(count * 3);
  const golden = Math.PI * (3 - Math.sqrt(5));
  for (let i = 0; i < count; ++i) {
    const y = 1 - (2 * (i + 0.5)) / count;
    const r = Math.sqrt(1 - y * y);
    xyz[i * 3] = radius * r * Math.cos(golden * i);
    xyz[i * 3 + 1] = radius * y;
    xyz[i * 3 + 2] = radius * r * Math.sin(golden * i);
  }
  return { count, getPosition: ofArray(xyz) };
}

const estimate = ({ count, getPosition }: { count: number; getPosition: (i: number, out: Vec3) => Vec3 }) =>
  estimateLayoutDimension(count, getPosition);

/** `estimateLayoutDimension` of at least `DimensionMinCount` items, each query's neighbours searched for among all */
function estimateBySearch(count: number, getPosition: (i: number, out: Vec3) => Vec3) {
  const n = Math.min(count, DimensionSampleSize);
  const items = Array.from({ length: n }, (_, k) =>
    getPosition(n === count ? k : Math.floor((pcgHash(k) / 0x1_0000_0000) * count), Vec3()),
  );
  const min = [0, 1, 2].map((d) => items.reduce((m, p) => Math.min(m, p[d]), Infinity));
  const max = [0, 1, 2].map((d) => items.reduce((m, p) => Math.max(m, p[d]), -Infinity));
  const bound = Math.max(...max.map((m, d) => m - min[d])) / 4;
  const queries = Array.from({ length: DimensionQueryCount }, (_, a) => items[pcgHash(a + 0x9e3779b9) % n]);
  const within = queries.map((q) =>
    items
      .map((p) => (p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2 + (p[2] - q[2]) ** 2)
      .filter((d) => d > 0 && d <= bound ** 2),
  );
  const nearest = within.map((ds) => ds.reduce((m, d) => Math.min(m, d), Infinity)).sort((a, b) => a - b);
  const near = 4 * Math.sqrt(nearest[queries.length >> 1]);
  const far = Math.min(bound, 4 * near);
  if (!(far > 2 * near)) return 3;
  const fit: [x: number, y: number][] = [];
  for (let r = 0; r < 8; ++r) {
    const radius = near * (far / near) ** (r / 7);
    const used = within.filter((_, a) =>
      queries[a].every((v, d) => max[d] - min[d] < 2 * radius || (v - min[d] >= radius && max[d] - v >= radius)),
    );
    const total = used.reduce((sum, ds) => sum + ds.filter((d) => Math.fround(d) <= radius * radius).length, 0);
    if (used.length >= 8 && total > 0) fit.push([Math.log(radius), Math.log(total / used.length)]);
  }
  const m = fit.length;
  if (m < 4) return 3;
  const sum = (get: (x: number, y: number) => number) => fit.reduce((s, [x, y]) => s + get(x, y), 0);
  const sx = sum((x) => x);
  const sy = sum((_, y) => y);
  const slope = (m * sum((x, y) => x * y) - sx * sy) / (m * sum((x) => x * x) - sx * sx);
  const intercept = (sy - slope * sx) / m;
  if (Math.sqrt(sum((x, y) => (y - intercept - slope * x) ** 2) / m) > DimensionMaxResidual) return 3;
  const whole = Math.round(slope);
  return Math.min(3, Math.max(1, Math.abs(slope - whole) <= 0.1 ? whole : Math.round(slope * 10) / 10));
}

describe('a layout dimension estimated from a sample', () => {
  it('a lattice line, sheet and cube', () => {
    expect(Math.abs(estimate(lattice(20_000, 1, 1)) - 1)).toBeLessThanOrEqual(0.2);
    expect(Math.abs(estimate(lattice(200, 200, 1)) - 2)).toBeLessThanOrEqual(0.2);
    expect(Math.abs(estimate(lattice(40, 40, 40)) - 3)).toBeLessThanOrEqual(0.2);
  });

  it('a disordered sheet (jittered), a thin shell (a sphere surface)', () => {
    expect(Math.abs(estimate(lattice(200, 200, 1, 0.4)) - 2)).toBeLessThanOrEqual(0.2);
    // a sheet rotated out of the axes, jittered: the dimension is the layout's, not its axes'
    const sheet = lattice(180, 180, 1, 0.3);
    const tilted = (i: number, out: Vec3) => {
      sheet.getPosition(i, out);
      return Vec3.set(out, out[0], out[1] * 0.6 - out[2] * 0.8, out[1] * 0.8 + out[2] * 0.6);
    };
    expect(Math.abs(estimateLayoutDimension(sheet.count, tilted) - 2)).toBeLessThanOrEqual(0.2);
    expect(Math.abs(estimate(shell(40_000, 60)) - 2)).toBeLessThanOrEqual(0.2);
  });

  it('a sheet of a million particles: its sample of a fixed size', () => {
    // generated, not stored: positions read by index as a pack's are
    const n = 1000;
    const getPosition = (i: number, out: Vec3) =>
      Vec3.set(
        out,
        (i % n) + 0.3 * jitter(i * 3),
        Math.floor(i / n) + 0.3 * jitter(i * 3 + 1),
        0.1 * jitter(i * 3 + 2),
      );
    expect(Math.abs(estimateLayoutDimension(n * n, getPosition) - 2)).toBeLessThanOrEqual(0.2);
  });

  it('clusters about a void (the centroid in none): compact, no one dimension across their gaps', () => {
    // eight cubes of 12³ at the corners of a box 200 across
    const c = 12;
    const n = c * c * c;
    const getPosition = (i: number, out: Vec3) => {
      const b = Math.floor(i / n);
      const j = i % n;
      return Vec3.set(
        out,
        (j % c) + (b & 1) * 200,
        (Math.floor(j / c) % c) + ((b >> 1) & 1) * 200,
        Math.floor(j / (c * c)) + ((b >> 2) & 1) * 200,
      );
    };
    expect(estimateLayoutDimension(8 * n, getPosition)).toBe(3);
  });

  it('a rod 10:1 (compact at the near radii, a line past its width): compact, its counts off one line', () => {
    expect(estimate(lattice(100, 10, 10))).toBe(3);
  });

  it('the same as by a search of all items for neighbours', () => {
    const found = new Set<number>();
    for (let i = 0; i < 60; ++i) {
      const u = (k: number) => (jitter(1000 * i + k) + 1) / 2;
      // of the dimension `power` sets about: denser to one side on two axes, thinner on the third
      const size = [100, 100 * u(1), 60 * u(2) ** 3];
      const power = 1 + 1.5 * u(3);
      const count = 1200 + Math.floor(3000 * u(4));
      const getPosition = (k: number, out: Vec3) => {
        const v = (d: number) => (jitter(1e6 * (i + 1) + 3 * k + d) + 1) / 2;
        return Vec3.set(out, size[0] * v(0) - 300, size[1] * v(1) ** power + 12.3, size[2] * v(2) ** power);
      };
      const expected = estimateBySearch(count, getPosition);
      expect(estimateLayoutDimension(count, getPosition), `${i}`).toBe(expected);
      found.add(expected);
    }
    // fits off a whole dimension too, not the compact ones' fallback alone
    expect(found.size).toBeGreaterThan(5);
  });

  it('a small target: compact (too few to tell)', () => {
    expect(estimate(lattice(500, 1, 1))).toBe(3);
    expect(estimate(lattice(30, 30, 1))).toBe(3);
  });
});
