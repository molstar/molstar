/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { PCG } from '@molstar/core/data/util/hash-functions';
import { isBounded, itWithin } from '@molstar/test-harness/timing';
import { SphereGrid } from '../lookup3d/sphere-grid.js';

type Ball = readonly [x: number, y: number, z: number, r: number];

/** Every sphere against the query, the definition of an overlap */
function bruteOverlaps(balls: readonly Ball[], [x, y, z, r]: Ball, gap: number) {
  return balls.some(([bx, by, bz, br]) => {
    const limit = r + br + gap;
    return limit > 0 && (bx - x) ** 2 + (by - y) ** 2 + (bz - z) ** 2 < limit * limit;
  });
}

const Radii: Record<string, (r: () => number) => number> = {
  'one radius': () => 1,
  points: () => 0,
  'radii of 0 to 3': (r) => 3 * r(),
  // one in fifty is a hundred times the others
  'radii far apart': (r) => (r() < 0.02 ? 20 : 0.2 * (0.5 + r())),
};

describe('SphereGrid', () => {
  for (const [name, radius] of Object.entries(Radii)) {
    for (const cellSize of [0.1, 2, 50]) {
      it(`answers as a pass over every sphere between inserts: ${name}, cells of ${cellSize}`, () => {
        const rng = new PCG(5);
        const rand = () => rng.float();
        // about the origin, so that cells of negative indices are used too
        const ball = (): Ball => [60 * rand() - 30, 60 * rand() - 30, 60 * rand() - 30, radius(rand)];
        const grid = new SphereGrid(cellSize, 4);
        const balls: Ball[] = [];
        const seen = [0, 0];
        for (let i = 0; i < 400; ++i) {
          for (const gap of [0, 2.5, -0.5]) {
            const q = ball();
            const expected = bruteOverlaps(balls, q, gap);
            expect(grid.overlaps(...q, gap)).toBe(expected);
            seen[+expected]++;
          }
          const b = ball();
          expect(grid.add(...b)).toBe(i);
          balls.push(b);
          expect(grid.count).toBe(i + 1);
        }
        expect(Math.min(...seen)).toBeGreaterThan(20);
      });
    }
  }

  it('places spheres one after another with no two nearer than the gap', () => {
    const rng = new PCG(9);
    const grid = new SphereGrid(3);
    const placed: Ball[] = [];
    let refused = 0;
    for (let i = 0; i < 2000; ++i) {
      const q: Ball = [40 * rng.float(), 40 * rng.float(), 40 * rng.float(), 0.5 + 1.5 * rng.float()];
      if (grid.overlaps(...q, 0.25)) {
        refused++;
        continue;
      }
      grid.add(...q);
      placed.push(q);
    }
    expect(refused).toBeGreaterThan(100);
    for (let i = 0; i < placed.length; ++i) {
      expect(bruteOverlaps(placed.slice(i + 1), placed[i], 0.25)).toBe(false);
    }
  });

  it('tells spheres that touch, or are the gap apart, from those nearer', () => {
    const grid = new SphereGrid(1);
    expect(grid.overlaps(0, 0, 0, 1e9)).toBe(false);
    grid.add(0, 0, 0, 1);
    expect(grid.overlaps(3, 0, 0, 2)).toBe(false);
    expect(grid.overlaps(2.999, 0, 0, 2)).toBe(true);
    expect(grid.overlaps(3.5, 0, 0, 2, 0.5)).toBe(false);
    expect(grid.overlaps(3.499, 0, 0, 2, 0.5)).toBe(true);
    expect(grid.overlaps(2.5, 0, 0, 2, -0.5)).toBe(false);
    expect(grid.overlaps(2.499, 0, 0, 2, -0.5)).toBe(true);
    // a gap past both radii leaves nothing that overlaps, even at one center
    expect(grid.overlaps(0, 0, 0, 2, -4)).toBe(false);
    const mixed = new SphereGrid(10);
    mixed.add(0, 0, 0, 1);
    mixed.add(5, 0, 0, 4);
    expect(mixed.overlaps(0, 0, 0, 0, -3)).toBe(false);
  });

  it('takes a query wider than the grid, and places far from the origin', () => {
    const grid = new SphereGrid(1e-3);
    for (let i = 0; i < 50; ++i) grid.add(i, 0, 0, 1e-4);
    expect(grid.overlaps(0, 1e6, 0, 1e6 - 1)).toBe(false);
    expect(grid.overlaps(0, 1e6, 0, 1e6)).toBe(true);
    expect(grid.overlaps(0, 0, 0, Infinity)).toBe(true);
    grid.add(1e15, -1e15, 1e15, 1);
    expect(grid.overlaps(1e15 + 1, -1e15, 1e15, 0.5)).toBe(true);
    expect(grid.overlaps(1e15 + 4, -1e15, 1e15, 0.5)).toBe(false);
  });

  it('is empty again when cleared', () => {
    const grid = new SphereGrid(2);
    grid.add(1, 2, 3, 4);
    grid.clear();
    expect(grid.count).toBe(0);
    expect(grid.overlaps(1, 2, 3, 4)).toBe(false);
    expect(grid.add(9, 9, 9, 1)).toBe(0);
    expect(grid.overlaps(9, 9, 9, 1)).toBe(true);
    expect(grid.overlaps(1, 2, 3, 4)).toBe(false);
  });

  it('refuses a sphere or a cell size that is not one', () => {
    const grid = new SphereGrid(2);
    for (const b of [
      [NaN, 0, 0, 1],
      [0, Infinity, 0, 1],
      [0, 0, 0, -1],
      [0, 0, 0, NaN],
      [0, 0, 0, Infinity],
    ] as Ball[]) {
      expect(() => grid.add(...b)).toThrow(RangeError);
    }
    expect(grid.count).toBe(0);
    for (const cellSize of [0, -1, NaN, Infinity]) expect(() => new SphereGrid(cellSize)).toThrow(RangeError);
    for (const capacity of [-1, NaN, Infinity]) expect(() => new SphereGrid(2, capacity)).toThrow(RangeError);
  });

  it('takes spheres past the capacity it was made with, none included', () => {
    const grid = new SphereGrid(2, 0);
    for (let i = 0; i < 10; ++i) grid.add(10 * i, 0, 0, 1);
    expect(grid.count).toBe(10);
    expect(grid.overlaps(90, 0, 0, 1)).toBe(true);
    expect(grid.overlaps(95, 0, 0, 1)).toBe(false);
  });

  it('reaches a sphere as large as its cell takes, at the very distance where they meet', () => {
    const rng = new PCG(12);
    const unit = () => rng.float() - 0.5;
    const grid = new SphereGrid(2);
    // so far apart that a query is near one, and so many that it reads the cells
    const balls = Array.from({ length: 500 }, (_, i): Ball => {
      return [100 * (i % 10) + unit(), 100 * (Math.floor(i / 10) % 10) + unit(), 100 * Math.floor(i / 100) + unit(), 1];
    });
    for (const b of balls) grid.add(...b);
    for (let i = 0; i < 2000; ++i) {
      const [x, y, z, r] = balls[i % balls.length];
      const q = 0.2 + rng.float();
      // near an axis, where the box of the query ends at the sphere's center
      const d = [0.1 * unit(), 0.1 * unit(), 0.1 * unit()];
      d[i % 3] = rng.float() < 0.5 ? -1 : 1;
      const length = Math.hypot(...d);
      const at = (share: number): Ball => {
        const s = ((r + q) * share) / length;
        return [x + s * d[0], y + s * d[1], z + s * d[2], q];
      };
      expect(grid.overlaps(...at(1 - 1e-9))).toBe(true);
      expect(grid.overlaps(...at(1 + 1e-9))).toBe(false);
    }
  });

  it('answers where a cell index has no next one, with spheres enough to read the cells', () => {
    const grid = new SphereGrid(2);
    for (let i = 0; i < 1000; ++i) grid.add(10 * i, 0, 0, 1);
    grid.add(1e18, 0, 0, 1);
    expect(grid.overlaps(1e18, 1.5, 0, 1)).toBe(true);
    expect(grid.overlaps(1e18, 50, 0, 1)).toBe(false);
    expect(grid.overlaps(-1e18, 0, 0, 1)).toBe(false);
  });

  itWithin('queries many spheres, a few large ones among them', (within) => {
    const n = isBounded(within) ? 100_000 : 1_000;
    const queries = isBounded(within) ? 100_000 : 500;
    const rng = new PCG(3);
    // a tenth of the volume filled, whatever the count
    const side = Math.cbrt((n * 4.19) / 0.1);
    const at = () => side * rng.float();
    const grid = new SphereGrid(2);
    const balls: Ball[] = [];
    for (let i = 0; i < n; ++i) {
      const b: Ball = [at(), at(), at(), i % 10_000 === 0 ? 10 : 1];
      grid.add(...b);
      balls.push(b);
    }
    const qs = Array.from({ length: queries }, (): Ball => [at(), at(), at(), 1]);
    const count = (from: readonly Ball[]) => {
      let hits = 0;
      for (const [x, y, z, r] of from) if (grid.overlaps(x, y, z, r, 0.5)) hits++;
      return hits;
    };
    if (isBounded(within)) count(qs);
    const hits = within(QueriesMs, () => count(qs));
    expect(hits).toBeGreaterThan(0);
    const some = qs.slice(0, 200);
    expect(count(some)).toBe(some.filter((q) => bruteOverlaps(balls, q, 0.5)).length);
  });
});

/** The bound on 100,000 queries among 100,000 spheres, in milliseconds, with headroom for a slower machine */
const QueriesMs = 200;
