/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { RuntimeContext } from '@molstar/core/task';
import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { Interval } from '@molstar/core/data/int/interval';
import type { SortedArray } from '@molstar/core/data/int/sorted-array';
import { PCG, pcgHash } from '@molstar/core/data/util/hash-functions';
import type { PositionData } from './common.js';
import { NearestGrid3D } from './lookup3d/nearest-grid.js';
import { Vec3 } from '../linear-algebra/3d/vec3.js';

/** cluster centres, one per cluster, as coordinate arrays */
export interface Centroids3D {
  readonly x: Float64Array;
  readonly y: Float64Array;
  readonly z: Float64Array;
}

export interface Clustering3D {
  /**
   * the cluster of each point, by ordinal position (index into `position.indices`); -1 for a point
   * with a non-finite coordinate, which is in no cluster
   */
  readonly assignment: Int32Array;
  /** the cluster count, the seeds' count; clusters may end up empty */
  readonly k: number;
  readonly centroids: Centroids3D;
}

/**
 * The mean of each cluster's points, for an assignment by ordinal position (labels in `[0, k)`;
 * other labels, and points with a non-finite coordinate, are left out): seed centres from a
 * binning. An empty cluster's centre is NaN (drop or reseed it before clustering). One pass in
 * memory order.
 */
export function clusterMeans(position: PositionData, assignment: ArrayLike<number>, k: number): Centroids3D {
  const { indices, x, y, z } = position;
  const n = OrderedSet.size(indices);
  const { i0, ia } = indexReader(indices);
  const cx = new Float64Array(k),
    cy = new Float64Array(k),
    cz = new Float64Array(k);
  const count = new Int32Array(k);
  for (let t = 0; t < n; ++t) {
    const i = ia === undefined ? i0 + t : ia[t];
    const c = assignment[t];
    if (!(c >= 0 && c < k) || !isFinitePoint(x[i], y[i], z[i])) continue;
    cx[c] += x[i];
    cy[c] += y[i];
    cz[c] += z[i];
    count[c]++;
  }
  for (let c = 0; c < k; ++c) {
    cx[c] /= count[c];
    cy[c] /= count[c];
    cz[c] /= count[c];
  }
  return { x: cx, y: cy, z: cz };
}

/** the starting cluster of each point (by ordinal position), a hint for the first assignment: a seeding binning's bin */
type InitialAssignment = ArrayLike<number>;

export interface KMeans3DOptions {
  /** the most passes; stops early once no point changes cluster */
  iterations: number;
  /** each point's seed cluster, if known: it speeds up the first assignment (`NearestGrid3D.nearest`'s hint) */
  initialAssignment?: InitialAssignment;
  /** the nearest-centre grid's cell size (`NearestGrid3D`); by default about one centre per cell */
  cellSize?: number;
  /**
   * whether a pass's empty clusters are reseeded at the points farthest from their centres (the default); off, an
   * empty cluster keeps its centre (a later pass may give it points again): what a GPU pass computes alike, with no
   * global selection of the farthest points (the blob surface's clustering: under 0.1% more error from `blobSize` 8,
   * where clusters seldom empty, 1-2% at 4)
   */
  reseedEmpty?: boolean;
}

/**
 * k-means (Lloyd's algorithm) from the given seed centres: each iteration assigns every point to
 * its exact nearest centre and moves each centre to the mean of its points. The empty clusters of a
 * pass are reseeded to the points farthest from their assigned centres, one each, which move into
 * them (distinct points; found in one scan for all of them), unless `reseedEmpty` is off. Seeding is the caller's (a spatial binning gives both `k` and
 * well-spread centres).
 */
export async function kMeans3D(
  ctx: RuntimeContext,
  position: PositionData,
  seeds: Centroids3D,
  options: KMeans3DOptions,
): Promise<Clustering3D> {
  const lloyd = createLloyd(position, seeds, options);
  for (let iter = 0; iter < options.iterations && lloyd; ++iter) {
    if (ctx.shouldUpdate) await ctx.update({ message: 'k-means clustering', current: iter, max: options.iterations });
    if (!lloyd.step()) break;
  }
  return lloyd?.result ?? emptyClustering(position, seeds, options);
}

/** `kMeans3D` without progress updates, for a synchronous caller (a few thousand points: a color palette's samples) */
export function kMeans3DSync(position: PositionData, seeds: Centroids3D, options: KMeans3DOptions): Clustering3D {
  const lloyd = createLloyd(position, seeds, options);
  for (let iter = 0; iter < options.iterations && lloyd; ++iter) {
    if (!lloyd.step()) break;
  }
  return lloyd?.result ?? emptyClustering(position, seeds, options);
}

function emptyClustering(position: PositionData, seeds: Centroids3D, options: KMeans3DOptions): Clustering3D {
  const centroids = { x: Float64Array.from(seeds.x), y: Float64Array.from(seeds.y), z: Float64Array.from(seeds.z) };
  return {
    assignment: startingAssignment(OrderedSet.size(position.indices), options.initialAssignment),
    k: seeds.x.length,
    centroids,
  };
}

/** Lloyd's iterations over `position` from `seeds`, one per `step` (whether a point changed cluster); none for no points or no seeds */
function createLloyd(position: PositionData, seeds: Centroids3D, options: KMeans3DOptions) {
  const { cellSize, initialAssignment, reseedEmpty = true } = options;
  const { indices, x, y, z } = position;
  const n = OrderedSet.size(indices);
  const { i0, ia } = indexReader(indices);
  const k = seeds.x.length;
  if (k === 0 || n === 0) return undefined;
  const cx = Float64Array.from(seeds.x),
    cy = Float64Array.from(seeds.y),
    cz = Float64Array.from(seeds.z);
  const centroids = { x: cx, y: cy, z: cz };
  const assignment = startingAssignment(n, initialAssignment);
  const invalid = nonFinitePoints(position, n, i0, ia);
  if (invalid) for (let t = 0; t < n; ++t) if (invalid[t]) assignment[t] = -1;

  const grid = new NearestGrid3D(k, cellSize);
  const sums = new Float64Array(k * 3);
  const counts = new Int32Array(k);
  // the first pass moves the centres off the seeds even when no point changes cluster (a hint
  // that is already each point's nearest seed)
  let first = true;

  const step = () => {
    let changed = first;
    first = false;

    grid.build(cx, cy, cz);
    for (let t = 0; t < n; ++t) {
      if (invalid?.[t]) continue;
      const i = ia === undefined ? i0 + t : ia[t];
      const best = grid.nearest(x[i], y[i], z[i], assignment[t]);
      if (assignment[t] !== best) {
        assignment[t] = best;
        changed = true;
      }
    }

    sums.fill(0);
    counts.fill(0);
    for (let t = 0; t < n; ++t) {
      const c = assignment[t];
      if (c < 0) continue;
      const i = ia === undefined ? i0 + t : ia[t];
      sums[c * 3] += x[i];
      sums[c * 3 + 1] += y[i];
      sums[c * 3 + 2] += z[i];
      counts[c]++;
    }

    for (let c = 0; c < k; ++c) {
      if (counts[c] === 0) continue;
      cx[c] = sums[c * 3] / counts[c];
      cy[c] = sums[c * 3 + 1] / counts[c];
      cz[c] = sums[c * 3 + 2] / counts[c];
    }
    if (!reseedEmpty) return changed;
    // empty clusters, in order: each reseeded to the next of the points farthest from their
    // centres (this pass's means), which moves into it; never a cluster's only point, which would
    // empty that one. The candidates come from one scan for all empty clusters (a scan per empty
    // cluster is O(n k) a pass: 1M atoms at blobSize 4, 38 s); a round repeats only when a skipped
    // candidate left clusters empty
    let empty = 0;
    for (let c = 0; c < k; ++c) if (counts[c] === 0) empty++;
    let nextEmpty = 0;
    while (empty > 0) {
      const m = farthestPoints(empty);
      if (m === 0) break; // no cluster with a point to spare
      for (let j = 0; j < m && empty > 0; ++j) {
        const t = candT[j];
        const from = assignment[t];
        if (counts[from] <= 1) continue;
        while (counts[nextEmpty] > 0) nextEmpty++;
        const c = nextEmpty;
        const i = ia === undefined ? i0 + t : ia[t];
        counts[from]--;
        sums[from * 3] -= x[i];
        sums[from * 3 + 1] -= y[i];
        sums[from * 3 + 2] -= z[i];
        cx[from] = sums[from * 3] / counts[from];
        cy[from] = sums[from * 3 + 1] / counts[from];
        cz[from] = sums[from * 3 + 2] / counts[from];
        assignment[t] = c;
        counts[c] = 1;
        sums[c * 3] = x[i];
        sums[c * 3 + 1] = y[i];
        sums[c * 3 + 2] = z[i];
        cx[c] = x[i];
        cy[c] = y[i];
        cz[c] = z[i];
        empty--;
        // a point moved at distance 0 (fewer distinct points than clusters) changes no centre: not
        // a change, or the pass would never converge
        if (candD[j] > 0) changed = true;
      }
    }
    return changed;
  };

  // the reseed's candidates, farthest first (ties: the lower ordinal first)
  let candT = new Int32Array(0),
    candD = new Float64Array(0);
  /**
   * The `m` points farthest from their cluster's centre among clusters of 2 or more points, into
   * `candT`/`candD` sorted farthest first; returns how many (fewer when fewer points qualify). A
   * min-heap of size `m` (a binary heap on the typed arrays, inlined: `util/fibonacci-heap` allocates
   * a node per entry), so one scan is O(n log m).
   */
  const farthestPoints = (m: number) => {
    if (candT.length < m) {
      candT = new Int32Array(m);
      candD = new Float64Array(m);
    }
    // the root holds the nearest kept candidate: a smaller distance, or the same and a later ordinal
    const less = (a: number, b: number) => candD[a] < candD[b] || (candD[a] === candD[b] && candT[a] > candT[b]);
    const swap = (a: number, b: number) => {
      const t = candT[a];
      candT[a] = candT[b];
      candT[b] = t;
      const d = candD[a];
      candD[a] = candD[b];
      candD[b] = d;
    };
    const siftDown = (root: number, size: number) => {
      for (;;) {
        const l = 2 * root + 1,
          r = l + 1;
        let low = root;
        if (l < size && less(l, low)) low = l;
        if (r < size && less(r, low)) low = r;
        if (low === root) return;
        swap(root, low);
        root = low;
      }
    };
    let size = 0;
    for (let t = 0; t < n; ++t) {
      const a = assignment[t];
      if (a < 0 || counts[a] <= 1) continue;
      const i = ia === undefined ? i0 + t : ia[t];
      const dx = x[i] - cx[a],
        dy = y[i] - cy[a],
        dz = z[i] - cz[a];
      const dSq = dx * dx + dy * dy + dz * dz;
      if (size < m) {
        // sift up
        let j = size++;
        candT[j] = t;
        candD[j] = dSq;
        while (j > 0) {
          const parent = (j - 1) >> 1;
          if (!less(j, parent)) break;
          swap(j, parent);
          j = parent;
        }
      } else if (dSq > candD[0]) {
        // a later ordinal at an equal distance loses the tie: kept out
        candT[0] = t;
        candD[0] = dSq;
        siftDown(0, size);
      }
    }
    // heap sort: popping the nearest to the end leaves the farthest first
    for (let end = size - 1; end > 0; --end) {
      swap(0, end);
      siftDown(0, end);
    }
    return size;
  };

  return { step, result: { assignment, k, centroids } as Clustering3D };
}

export interface EMeans3DOptions {
  /** passes over the points */
  epochs: number;
  /** each point's seed cluster, if known: it speeds up the first epoch's assignment (`NearestGrid3D.nearest`'s hint) */
  initialAssignment?: InitialAssignment;
  /** the nearest-centre grid's cell size (`NearestGrid3D`); by default about one centre per cell */
  cellSize?: number;
  /** batches per epoch; each batch moves the centres once (one without points keeps them) */
  batches?: number;
  /** the initial step (the weight of a batch's mean in a centre's running average), in (0, 1], cosine-decayed to a tenth */
  alpha0?: number;
  /**
   * at the end of each epoch but the last, a cluster that got no point in that epoch and whose
   * running count is below this fraction of the mean is revived
   */
  reviveFraction?: number;
  /** the seed of the batches and the revival directions */
  seed?: number;
}

/** e-means' step at batch `step` of `total`: `alpha0` cosine-decayed to a tenth of it (paper Eq. 5), at most 1 */
export function eMeansStep(alpha0: number, step: number, total: number) {
  return Math.min(1, alpha0 * (0.1 + 0.9 * 0.5 * (1 + Math.cos((Math.PI * step) / total))));
}

/** `eMeansBatch`'s key of an epoch: a hash of the seed and the epoch */
export function eMeansEpochKey(seed: number, epoch: number) {
  return pcgHash((seed + pcgHash(epoch)) >>> 0);
}

/**
 * The batch of the point at `t` (its place in the position's indices) in the epoch of `epochKey` (`eMeansEpochKey`):
 * a hash of the two, its high 16 bits scaled to `batches`. Integer operations only, so the GPU draws the same batches
 * (exact in u32 for `batches` up to 2^16)
 */
export function eMeansBatch(t: number, epochKey: number, batches: number) {
  return Math.floor(((pcgHash((t + epochKey) >>> 0) >>> 16) * batches) / 0x10000);
}

export const DefaultEMeans3DOptions = {
  batches: 32,
  alpha0: 0.6,
  reviveFraction: 0.1,
  seed: 42,
};

/**
 * e-means (Bessa et al., "e-means: outperforming k-means (in one-tenth the epochs)", arXiv
 * 2611.09501) from the given seed centres: a mini-batch k-means whose centres are running averages
 * `S_j / N_j` of the points assigned to them, updated once per batch with a step that decays over
 * the run (cosine, `alpha0` to a tenth of it). A cluster that no point chose in an epoch is
 * revived at the epoch's end by splitting one of the largest clusters. Only such dead ones: a
 * small cluster that merely misses batches (an isolated ligand, an ion; most clusters at small
 * `blobSize`) is real, and moving it next to a large one would leave its points to a far centre.
 * Only at epoch ends: batches are redrawn each epoch, so a cluster of one point can go almost two
 * epochs between batches that hold it (its point early in one epoch, late in the next), and a
 * window of an epoch's batches checked mid-epoch revives it. The paper seeds at random, which
 * needs more epochs; a spatial binning seeds better.
 *
 * Measured on whole structures' atoms (1k to 1M, seeded from 30 Å bins), in mean squared
 * point-to-centre distance: 2 epochs come within 1-3% of the k-means optimum (Lloyd run to
 * convergence), where 1 Lloyd iteration is 18-29% above it, 2 are 10-16% and 5 still 5-7%; an
 * epoch costs about 1.3x a Lloyd iteration (the batches' grid rebuilds and scattered reads). The
 * paper's scaling laws for the step and batch size are fitted on high-dimensional data and do not
 * apply in 3D: the defaults are this module's own sweep.
 *
 * Batches are random subsets of the points (fresh each epoch, by a hash of the point's place, the
 * epoch and `seed`: `eMeansBatch`, which a GPU computes alike), each walked in memory order: a full
 * shuffle costs about 25% more for the cache misses. No revival in the last epoch: the result is
 * the last epoch's assignment, and a point assigned to a cluster before that cluster was moved
 * would keep a stale label. Deterministic for a given `seed`.
 */
export async function eMeans3D(
  ctx: RuntimeContext,
  position: PositionData,
  seeds: Centroids3D,
  options: EMeans3DOptions,
): Promise<Clustering3D> {
  const { epochs, cellSize, initialAssignment } = options;
  // `??`, not a spread: an option given as `undefined` keeps its default
  const alpha0 = options.alpha0 ?? DefaultEMeans3DOptions.alpha0;
  const reviveFraction = options.reviveFraction ?? DefaultEMeans3DOptions.reviveFraction;
  const seed = options.seed ?? DefaultEMeans3DOptions.seed;
  const { indices, x, y, z } = position;
  const n = OrderedSet.size(indices);
  const { i0, ia } = indexReader(indices);
  const k = seeds.x.length;
  const cx = Float64Array.from(seeds.x),
    cy = Float64Array.from(seeds.y),
    cz = Float64Array.from(seeds.z);
  const centroids = { x: cx, y: cy, z: cz };
  const assignment = startingAssignment(n, initialAssignment);
  const invalid = nonFinitePoints(position, n, i0, ia);
  if (invalid) for (let t = 0; t < n; ++t) if (invalid[t]) assignment[t] = -1;
  if (k === 0 || n === 0 || epochs < 1) return { assignment, k, centroids };

  // not clamped to the points: a batch without points only decays the counts (its centres stay), and a GPU running
  // many point sets at once takes the same batches for each
  const batches = Math.max(1, Math.floor(options.batches ?? DefaultEMeans3DOptions.batches));

  // running sums and counts; the seed centre enters with a negligible weight, so the first batch
  // a cluster gets replaces it (paper Alg. 1)
  const S = new Float64Array(k * 3);
  const N = new Float64Array(k).fill(1e-10);
  for (let c = 0; c < k; ++c) {
    S[c * 3] = cx[c] * N[c];
    S[c * 3 + 1] = cy[c] * N[c];
    S[c * 3 + 2] = cz[c] * N[c];
  }
  // a count decayed to 0 (a step of 1 and a batch without the cluster) keeps the centre where it is
  const readCentroids = () => {
    for (let c = 0; c < k; ++c) {
      if (!(N[c] > 0)) continue;
      cx[c] = S[c * 3] / N[c];
      cy[c] = S[c * 3 + 1] / N[c];
      cz[c] = S[c * 3 + 2] / N[c];
    }
  };
  readCentroids();

  const grid = new NearestGrid3D(k, cellSize);

  const order = new Int32Array(n);
  const batchOf = batches <= 256 ? new Uint8Array(n) : new Int32Array(n);
  const batchStart = new Int32Array(batches + 1);
  const batchCount = new Float64Array(k);
  const batchSum = new Float64Array(k * 3);
  /** the step a cluster last got a point (-1: none yet; a seed counts as no point) */
  const lastSeen = new Int32Array(k).fill(-1);
  const revival = { order: new Int32Array(k), dead: [] as number[] };

  const pcg = new PCG(seed);
  const random = () => pcg.float();

  const total = epochs * batches;
  let step = 0;
  for (let epoch = 0; epoch < epochs; ++epoch) {
    // random batch membership, each batch in memory order: a counting sort by batch, as
    // `bucketsByLabel` (data/util/buckets), inlined to reuse its arrays across epochs
    batchStart.fill(0);
    const epochKey = eMeansEpochKey(seed, epoch);
    for (let t = 0; t < n; ++t) {
      const b = eMeansBatch(t, epochKey, batches);
      batchOf[t] = b;
      batchStart[b + 1]++;
    }
    for (let b = 0; b < batches; ++b) batchStart[b + 1] += batchStart[b];
    const fill = batchStart.slice(0, batches);
    for (let t = 0; t < n; ++t) order[fill[batchOf[t]]++] = t;

    for (let b = 0; b < batches; ++b, ++step) {
      if (ctx.shouldUpdate) await ctx.update({ message: 'e-means clustering', current: step, max: total });

      grid.build(cx, cy, cz);
      batchCount.fill(0);
      batchSum.fill(0);
      for (let q = batchStart[b], end = batchStart[b + 1]; q < end; ++q) {
        const t = order[q];
        if (invalid?.[t]) continue;
        const i = ia === undefined ? i0 + t : ia[t];
        const c = grid.nearest(x[i], y[i], z[i], assignment[t]);
        assignment[t] = c;
        lastSeen[c] = step;
        batchCount[c]++;
        batchSum[c * 3] += x[i];
        batchSum[c * 3 + 1] += y[i];
        batchSum[c * 3 + 2] += z[i];
      }

      // paper Eqs. 2 and 5: S, N <- gamma * (S, N) + alpha * (batch sum, batch count)
      const alpha = eMeansStep(alpha0, step, total);
      const gamma = 1 - alpha;
      for (let c = 0; c < k; ++c) {
        N[c] = gamma * N[c] + alpha * batchCount[c];
        S[c * 3] = gamma * S[c * 3] + alpha * batchSum[c * 3];
        S[c * 3 + 1] = gamma * S[c * 3 + 1] + alpha * batchSum[c * 3 + 1];
        S[c * 3 + 2] = gamma * S[c * 3 + 2] + alpha * batchSum[c * 3 + 2];
      }

      if (b === batches - 1 && epoch < epochs - 1) {
        reviveClusters(S, N, k, reviveFraction, random, lastSeen, step, batches, revival);
      }
      readCentroids();
    }
  }

  return { assignment, k, centroids };
}

/**
 * The point indices read as `i0 + t` (an interval) or `ia[t]` (a sorted array) in the hot loops:
 * `OrderedSet.getAt` checks the set's kind on every call, which costs about as much as the
 * nearest-centre query itself (1M points: 105 ms a pass without, 183 ms with)
 */
function indexReader(indices: OrderedSet): { i0: number; ia: SortedArray | undefined } {
  return OrderedSet.isInterval(indices) ? { i0: Interval.start(indices), ia: undefined } : { i0: 0, ia: indices };
}

/** the given starting clusters, -1 (unassigned) without */
function startingAssignment(n: number, initial?: InitialAssignment) {
  const assignment = new Int32Array(n).fill(-1);
  if (initial) for (let t = 0; t < n; ++t) assignment[t] = initial[t];
  return assignment;
}

/**
 * Revives each dead cluster (no point for the last `window` steps: the epoch that ends) whose running
 * count is below `fraction` of the mean: one of the largest clusters is split in two, half its
 * count each, centres 1 Å either side of its own along a random direction (the paper follows
 * Faiss's split, a relative perturbation, which in 3D world coordinates would scale with the
 * distance to the origin). The donors are the clusters by count, largest first, one each: one
 * sort a round, where a scan for the largest per dead cluster is O(k^2).
 */
function reviveClusters(
  S: Float64Array,
  N: Float64Array,
  k: number,
  fraction: number,
  random: () => number,
  lastSeen: Int32Array,
  step: number,
  window: number,
  scratch: { order: Int32Array; dead: number[] },
) {
  let mean = 0;
  for (let c = 0; c < k; ++c) mean += N[c];
  mean /= k;
  const dead = scratch.dead;
  dead.length = 0;
  for (let c = 0; c < k; ++c) {
    if (step - lastSeen[c] >= window && N[c] < fraction * mean) dead.push(c);
  }
  if (dead.length === 0) return;
  const order = scratch.order;
  for (let c = 0; c < k; ++c) order[c] = c;
  order.sort((a, b) => N[b] - N[a]);
  const dir = Vec3();
  for (let j = 0; j < dead.length && j < k; ++j) {
    const c = dead[j];
    const donor = order[j];
    if (!(N[donor] > 0) || step - lastSeen[donor] >= window) break; // no live donor left
    const ox = S[donor * 3] / N[donor],
      oy = S[donor * 3 + 1] / N[donor],
      oz = S[donor * 3 + 2] / N[donor];
    Vec3.set(dir, random() - 0.5, random() - 0.5, random() - 0.5);
    Vec3.normalize(dir, dir);
    const half = N[donor] / 2;
    N[donor] = half;
    N[c] = half;
    S[donor * 3] = (ox + dir[0]) * half;
    S[donor * 3 + 1] = (oy + dir[1]) * half;
    S[donor * 3 + 2] = (oz + dir[2]) * half;
    S[c * 3] = (ox - dir[0]) * half;
    S[c * 3 + 1] = (oy - dir[1]) * half;
    S[c * 3 + 2] = (oz - dir[2]) * half;
    lastSeen[c] = step; // a fresh window for the revived one
  }
}

function isFinitePoint(x: number, y: number, z: number) {
  return Number.isFinite(x) && Number.isFinite(y) && Number.isFinite(z);
}

/** which points have a non-finite coordinate, undefined when none do (one pass, before the iterations) */
function nonFinitePoints(position: PositionData, n: number, i0: number, ia: SortedArray | undefined) {
  const { x, y, z } = position;
  let invalid: Uint8Array | undefined;
  for (let t = 0; t < n; ++t) {
    const i = ia === undefined ? i0 + t : ia[t];
    if (isFinitePoint(x[i], y[i], z[i])) continue;
    invalid ??= new Uint8Array(n);
    invalid[t] = 1;
  }
  return invalid;
}
