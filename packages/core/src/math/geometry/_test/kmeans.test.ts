/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { PCG } from '@molstar/core/data/util/hash-functions';
import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { type Centroids3D, type Clustering3D, clusterMeans, eMeans3D, kMeans3D, kMeans3DSync } from '../kmeans.js';
import type { PositionData } from '../common.js';

const ctx = SyncRuntimeContext;

/** `clumps` clumps of `perClump` points (spread 1) around centres 20 apart on a line */
function clumps(count: number, perClump: number, seed: number) {
  const pcg = new PCG(seed);
  const n = count * perClump;
  const x = new Float64Array(n),
    y = new Float64Array(n),
    z = new Float64Array(n);
  for (let c = 0; c < count; ++c) {
    for (let j = 0; j < perClump; ++j) {
      const i = c * perClump + j;
      x[i] = c * 20 + pcg.float() - 0.5;
      y[i] = pcg.float() - 0.5;
      z[i] = pcg.float() - 0.5;
    }
  }
  return { x, y, z, indices: OrderedSet.ofBounds(0, n) } satisfies PositionData;
}

/** a random cloud in a 100 Å box */
function cloud(n: number, seed: number) {
  const pcg = new PCG(seed);
  const x = new Float64Array(n),
    y = new Float64Array(n),
    z = new Float64Array(n);
  for (let i = 0; i < n; ++i) {
    x[i] = pcg.float() * 100;
    y[i] = pcg.float() * 100;
    z[i] = pcg.float() * 100;
  }
  return { x, y, z, indices: OrderedSet.ofBounds(0, n) } satisfies PositionData;
}

/** `k` seeds taken from every `n / k`-th point */
function seedsOf(position: PositionData, k: number): Centroids3D {
  const n = OrderedSet.size(position.indices);
  const s = { x: new Float64Array(k), y: new Float64Array(k), z: new Float64Array(k) };
  for (let c = 0; c < k; ++c) {
    const i = Math.floor((c * n) / k);
    s.x[c] = position.x[i];
    s.y[c] = position.y[i];
    s.z[c] = position.z[i];
  }
  return s;
}

/** mean squared distance of each point to the mean of its cluster */
function error(position: PositionData, { assignment, k }: Clustering3D) {
  const n = assignment.length;
  const sum = new Float64Array(k * 3);
  const count = new Float64Array(k);
  for (let t = 0; t < n; ++t) {
    const c = assignment[t];
    sum[c * 3] += position.x[t];
    sum[c * 3 + 1] += position.y[t];
    sum[c * 3 + 2] += position.z[t];
    count[c]++;
  }
  let e = 0;
  for (let t = 0; t < n; ++t) {
    const c = assignment[t];
    e +=
      (position.x[t] - sum[c * 3] / count[c]) ** 2 +
      (position.y[t] - sum[c * 3 + 1] / count[c]) ** 2 +
      (position.z[t] - sum[c * 3 + 2] / count[c]) ** 2;
  }
  return e / n;
}

describe('clusterMeans', () => {
  it('averages each cluster, through position.indices, NaN for an empty one', () => {
    const position = {
      x: [9, 0, 2, 4],
      y: [9, 1, 1, 1],
      z: [9, 0, 0, 6],
      indices: OrderedSet.ofSortedArray([1, 2, 3]),
    };
    const m = clusterMeans(position, [0, 0, 2], 3);
    expect([m.x[0], m.y[0], m.z[0]]).toEqual([1, 1, 0]);
    expect(m.x[1]).toBeNaN();
    expect([m.x[2], m.y[2], m.z[2]]).toEqual([4, 1, 6]);
  });
});

describe('kMeans3D', () => {
  it('finds well-separated clumps from offset seeds', async () => {
    const p = clumps(5, 40, 1);
    // one seed per clump, 8 Å off its centre (seeds crowded into one clump would stay a local minimum)
    const seeds = { x: Float64Array.of(8, 28, 48, 68, 88), y: new Float64Array(5).fill(3), z: new Float64Array(5) };
    const r = await kMeans3D(ctx, p, seeds, { iterations: 50 });
    const labels = new Set<number>();
    for (let c = 0; c < 5; ++c) {
      const label = r.assignment[c * 40];
      for (let j = 1; j < 40; ++j) expect(r.assignment[c * 40 + j]).toBe(label);
      labels.add(label);
      expect(Math.abs(r.centroids.x[label] - c * 20)).toBeLessThan(0.5);
    }
    expect(labels.size).toBe(5);
  });

  it('never increases the error from one iteration to the next', async () => {
    const p = cloud(2000, 2);
    const seeds = seedsOf(p, 40);
    let prev = Infinity;
    for (let iterations = 1; iterations <= 8; ++iterations) {
      const e = error(p, await kMeans3D(ctx, p, seeds, { iterations }));
      expect(e).toBeLessThanOrEqual(prev + 1e-9);
      prev = e;
    }
  });

  it('reseeds an empty cluster', async () => {
    const p = clumps(2, 20, 3);
    // the third seed is nearest to no point
    const seeds = { x: Float64Array.of(0, 20, 1000), y: new Float64Array(3), z: new Float64Array(3) };
    const r = await kMeans3D(ctx, p, seeds, { iterations: 1 });
    expect(r.centroids.x[2]).toBeLessThan(100);
  });

  it('handles one cluster, more clusters than points, and no points', async () => {
    const p = clumps(1, 10, 4);
    const one = await kMeans3D(ctx, p, seedsOf(p, 1), { iterations: 3 });
    expect(Array.from(one.assignment)).toEqual(new Array(10).fill(0));

    const many = await kMeans3D(ctx, p, seedsOf(p, 10), { iterations: 3 });
    expect(new Set(many.assignment).size).toBe(10);

    const empty = { x: [], y: [], z: [], indices: OrderedSet.ofBounds(0, 0) };
    const none = await kMeans3D(ctx, empty, seedsOf(p, 3), { iterations: 3 });
    expect(none.assignment.length).toBe(0);
  });

  it('reads the points through position.indices, an interval or a sorted array', async () => {
    const p = clumps(3, 10, 5);
    const two = { x: Float64Array.of(20, 40), y: new Float64Array(2), z: new Float64Array(2) };
    const interval = await kMeans3D(ctx, { ...p, indices: OrderedSet.ofBounds(10, 30) }, two, { iterations: 2 });
    expect(Array.from(interval.assignment)).toEqual([...new Array(10).fill(0), ...new Array(10).fill(1)]);
    const three = { x: Float64Array.of(0, 20, 40), y: new Float64Array(3), z: new Float64Array(3) };
    const sorted = OrderedSet.ofSortedArray([0, 1, 2, 15, 25, 26]);
    const array = await kMeans3D(ctx, { ...p, indices: sorted }, three, { iterations: 2 });
    expect(Array.from(array.assignment)).toEqual([0, 0, 0, 1, 2, 2]);
  });

  it('is the same synchronously', async () => {
    const p = cloud(2000, 11);
    const seeds = seedsOf(p, 30);
    const a = await kMeans3D(ctx, p, seeds, { iterations: 4 });
    const b = kMeans3DSync(p, seeds, { iterations: 4 });
    expect(Array.from(b.assignment)).toEqual(Array.from(a.assignment));
    expect(Array.from(b.centroids.x)).toEqual(Array.from(a.centroids.x));
  });

  it('gives the same clusters with a starting assignment', async () => {
    const p = cloud(2000, 10);
    const seeds = seedsOf(p, 30);
    const initialAssignment = new Int32Array(2000).map((_, t) => t % 30);
    for (const iterations of [1, 3]) {
      const a = await kMeans3D(ctx, p, seeds, { iterations });
      const b = await kMeans3D(ctx, p, seeds, { iterations, initialAssignment });
      expect(error(p, b)).toBeCloseTo(error(p, a), 9);
    }
  });
});

describe('eMeans3D', () => {
  it('is deterministic for a seed', async () => {
    const p = cloud(2000, 6);
    const seeds = seedsOf(p, 40);
    const a = await eMeans3D(ctx, p, seeds, { epochs: 2 });
    const b = await eMeans3D(ctx, p, seeds, { epochs: 2 });
    expect(Array.from(a.assignment)).toEqual(Array.from(b.assignment));
    const c = await eMeans3D(ctx, p, seeds, { epochs: 2, seed: 7 });
    expect(Array.from(c.assignment)).not.toEqual(Array.from(a.assignment));
  });

  it('in 2 epochs comes within a few percent of converged k-means and beats 1 Lloyd iteration', async () => {
    const p = cloud(4000, 8);
    const seeds = seedsOf(p, 60);
    const best = error(p, await kMeans3D(ctx, p, seeds, { iterations: 100 }));
    const lloyd1 = error(p, await kMeans3D(ctx, p, seeds, { iterations: 1 }));
    const e2 = error(p, await eMeans3D(ctx, p, seeds, { epochs: 2 }));
    expect(e2).toBeLessThan(best * 1.05);
    expect(e2).toBeLessThan(lloyd1);
  });

  it('assigns every point and leaves the seeds as they are', async () => {
    const p = clumps(4, 30, 9);
    const seeds = seedsOf(p, 4);
    const before = Array.from(seeds.x);
    const r = await eMeans3D(ctx, p, seeds, { epochs: 1 });
    for (const a of r.assignment) expect(a).toBeGreaterThanOrEqual(0);
    expect(Array.from(seeds.x)).toEqual(before);
  });
});

/** a copy of `p` whose point `t` has a NaN x */
function withNaN(p: PositionData & { x: Float64Array }, t: number) {
  const x = Float64Array.from(p.x);
  x[t] = Number.NaN;
  return { ...p, x };
}

describe('non-finite points and options', () => {
  it('k-means and e-means leave a NaN point in no cluster and keep the others finite', async () => {
    const p = withNaN(clumps(3, 20, 12), 5);
    const seeds = { x: Float64Array.of(0, 20, 40), y: new Float64Array(3), z: new Float64Array(3) };
    for (const r of [
      await kMeans3D(ctx, p, seeds, { iterations: 3, initialAssignment: new Int32Array(60) }),
      kMeans3DSync(p, seeds, { iterations: 3 }),
      await eMeans3D(ctx, p, seeds, { epochs: 2, initialAssignment: new Int32Array(60) }),
    ]) {
      expect(r.assignment[5]).toBe(-1);
      for (let t = 0; t < 60; ++t) if (t !== 5) expect(r.assignment[t]).toBe(Math.floor(t / 20));
      for (let c = 0; c < 3; ++c) expect(Number.isFinite(r.centroids.x[c])).toBe(true);
    }
    const m = clusterMeans(
      p,
      new Int32Array(60).map((_, t) => Math.floor(t / 20)),
      3,
    );
    expect(Number.isFinite(m.x[0])).toBe(true);
  });

  it('keeps iterating when the hint is already the nearest seed of each point', async () => {
    const p = cloud(3000, 13);
    const seeds = seedsOf(p, 30);
    const nearest = (await kMeans3D(ctx, p, seeds, { iterations: 1 })).assignment;
    // the first pass of a run without a hint assigns to the nearest seed: the same hint
    const a = await kMeans3D(ctx, p, seeds, { iterations: 6, initialAssignment: nearest });
    const b = await kMeans3D(ctx, p, seeds, { iterations: 6 });
    expect(error(p, a)).toBeCloseTo(error(p, b), 9);
    expect(error(p, a)).toBeLessThan(error(p, await kMeans3D(ctx, p, seeds, { iterations: 1 })));
  });

  it('with fewer distinct points than clusters, stops early and leaves no cluster empty', () => {
    // three locations, ten points each, five clusters
    const n = 30;
    const p = {
      x: new Float64Array(n),
      y: new Float64Array(n),
      z: new Float64Array(n),
      indices: OrderedSet.ofBounds(0, n),
    };
    for (let i = 0; i < n; ++i) p.x[i] = (i % 3) * 10;
    const seeds = { x: Float64Array.of(0, 10, 20, 500, 600), y: new Float64Array(5), z: new Float64Array(5) };
    const r = kMeans3DSync(p, seeds, { iterations: 1000 });
    const counts = new Int32Array(5);
    for (const a of r.assignment) counts[a]++;
    for (const c of counts) expect(c).toBeGreaterThan(0);
  });

  it('reseeds several empty clusters of one pass to distinct points', () => {
    const p = clumps(2, 30, 14);
    // three seeds nearest to no point
    const seeds = {
      x: Float64Array.of(0, 20, 1000, 1001, 1002),
      y: new Float64Array(5),
      z: new Float64Array(5),
    };
    const r = kMeans3DSync(p, seeds, { iterations: 1 });
    const placed = new Set(
      [r.centroids.x[2], r.centroids.x[3], r.centroids.x[4]].map((v, i) => `${v},${r.centroids.y[i + 2]}`),
    );
    expect(placed.size).toBe(3);
  });

  it('leaves empty clusters at their centres with `reseedEmpty` off', () => {
    const p = clumps(2, 30, 14);
    const seeds = {
      x: Float64Array.of(0, 20, 1000, 1001, 1002),
      y: new Float64Array(5),
      z: new Float64Array(5),
    };
    const r = kMeans3DSync(p, seeds, { iterations: 3, reseedEmpty: false });
    for (const a of r.assignment) expect(a).toBeLessThan(2);
    expect(Array.from(r.centroids.x.subarray(2))).toEqual([1000, 1001, 1002]);
    // the clusters with points are Lloyd's as with reseeding where none empties
    const two = { x: seeds.x.slice(0, 2), y: seeds.y.slice(0, 2), z: seeds.z.slice(0, 2) };
    expect(Array.from(r.assignment)).toEqual(Array.from(kMeans3DSync(p, two, { iterations: 3 }).assignment));
  });

  it('reseeds past a candidate whose cluster it would empty', () => {
    // a cluster of two far-apart points (the two farthest, but only one to spare) and a tight clump
    const x = Float64Array.of(-50, 50, ...Array.from({ length: 10 }, (_, j) => 200 + j * 0.01));
    const p = { x, y: new Float64Array(12), z: new Float64Array(12), indices: OrderedSet.ofBounds(0, 12) };
    const seeds = { x: Float64Array.of(0, 200, 1000, 2000), y: new Float64Array(4), z: new Float64Array(4) };
    const r = kMeans3DSync(p, seeds, { iterations: 1 });
    const counts = new Int32Array(4);
    for (const a of r.assignment) counts[a]++;
    for (const c of counts) expect(c).toBeGreaterThan(0);
    expect(r.assignment[0]).not.toBe(r.assignment[1]);
  });

  it('e-means keeps finite centres at a step of 1, and an option given as undefined keeps its default', async () => {
    const p = cloud(3000, 15);
    const seeds = seedsOf(p, 200);
    const one = await eMeans3D(ctx, p, seeds, { epochs: 1, alpha0: 1, cellSize: 15 });
    for (const v of one.centroids.x) expect(Number.isFinite(v)).toBe(true);
    const plain = await eMeans3D(ctx, p, seeds, { epochs: 2 });
    const undef = await eMeans3D(ctx, p, seeds, {
      epochs: 2,
      alpha0: undefined,
      reviveFraction: undefined,
      seed: undefined,
      batches: undefined,
    });
    expect(Array.from(undef.assignment)).toEqual(Array.from(plain.assignment));
  });

  it('e-means keeps a small isolated group in a cluster of its own', async () => {
    // a dense ball (clusters of about 600 points) and a 20-point group 60 beyond it, as a ligand
    // next to a protein: small enough to look dead to a count threshold
    const pcg = new PCG(16);
    const n = 20000 + 20;
    const x = new Float64Array(n),
      y = new Float64Array(n),
      z = new Float64Array(n);
    for (let i = 0; i < 20000; ++i) {
      let a: number, b: number, c: number;
      do {
        a = pcg.float() * 2 - 1;
        b = pcg.float() * 2 - 1;
        c = pcg.float() * 2 - 1;
      } while (a * a + b * b + c * c > 1);
      x[i] = a * 50;
      y[i] = b * 50;
      z[i] = c * 50;
    }
    for (let i = 20000; i < n; ++i) {
      x[i] = 110 + pcg.float() * 3;
      y[i] = pcg.float() * 3;
      z[i] = pcg.float() * 3;
    }
    const p = { x, y, z, indices: OrderedSet.ofBounds(0, n) };
    // seeds on a 30 grid over the ball, and one at the group
    const sx: number[] = [],
      sy: number[] = [],
      sz: number[] = [];
    for (let a = -45; a <= 45; a += 30) {
      for (let b = -45; b <= 45; b += 30) {
        for (let c = -45; c <= 45; c += 30) {
          sx.push(a);
          sy.push(b);
          sz.push(c);
        }
      }
    }
    sx.push(111);
    sy.push(1);
    sz.push(1);
    const seeds = { x: Float64Array.from(sx), y: Float64Array.from(sy), z: Float64Array.from(sz) };
    const r = await eMeans3D(ctx, p, seeds, { epochs: 2 });
    const label = r.assignment[20000];
    for (let i = 20000; i < n; ++i) expect(r.assignment[i]).toBe(label);
    let shared = 0;
    for (let i = 0; i < 20000; ++i) if (r.assignment[i] === label) shared++;
    expect(shared).toBe(0);
    expect(r.centroids.x[label]).toBeGreaterThan(105);
  });

  it('e-means keeps an isolated point in a cluster of its own over several epochs', async () => {
    // batches are redrawn each epoch: a one-point cluster can go almost two epochs between batches
    // that hold it, which is not dead
    const p0 = cloud(3000, 17);
    const n = 3001;
    const x = Float64Array.of(...p0.x, 300),
      y = Float64Array.of(...p0.y, 50),
      z = Float64Array.of(...p0.z, 50);
    const p = { x, y, z, indices: OrderedSet.ofBounds(0, n) };
    const s = seedsOf(p0, 20);
    const seeds = { x: Float64Array.of(...s.x, 300), y: Float64Array.of(...s.y, 50), z: Float64Array.of(...s.z, 50) };
    for (const seed of [1, 2, 3, 4, 5]) {
      const r = await eMeans3D(ctx, p, seeds, { epochs: 5, seed });
      expect(r.assignment[3000]).toBe(20);
      expect(r.centroids.x[20]).toBeCloseTo(300, 6);
      for (let t = 0; t < 3000; ++t) expect(r.assignment[t]).not.toBe(20);
    }
  });
});
