/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { isTimingMode } from '@molstar/core/util/debug';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import type { ComputeContext } from '@molstar/graphics/gl/compute';
import type { ComputeBatchRun } from '@molstar/graphics/gl/compute/batch';
import type { PackedAtomsUnit } from '@molstar/graphics/gl/compute/packed-atoms-gather';
import type { PackedAtomStore } from '@molstar/graphics/gl/compute/packed-atoms';
import {
  computeGaussianDensityBricks,
  countGaussianDensityBricks,
  type GaussianDensityBrickAtoms,
  type GaussianDensityPackedAtoms,
  type GaussianDensitySegment,
  getGaussianDensityReach,
} from '@molstar/graphics/gl/compute/gaussian-density';
import {
  getSegmentBrickSlack,
  MolecularSurfaceSegmentRecordBytes,
} from '@molstar/graphics/gl/compute/molecular-surface';
import { IsosurfaceBrickSize } from '@molstar/graphics/gl/compute/marching-cubes/compute';
import type { ArenaExtractionResult } from '@molstar/graphics/gl/compute/marching-cubes/arena';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { GaussianDensityGridData } from '@molstar/graphics/geo/gaussian-density/gpu';
import {
  extractIsosurfaces,
  type IsosurfaceTarget,
} from '@molstar/graphics/geo/geometry/texture-mesh/compute-isosurface';
import { type BatchRequestEntry, collectBatchRequest, settleBatchRequest } from './batch-requests.js';

/** A unit's density (laid out, not computed) and the extraction of its isosurface into `target` */
export interface GaussianSurfaceRequest {
  readonly graphics: GraphicsContext & { compute: ComputeContext };
  readonly density: GaussianDensityGridData;
  readonly smoothness: number;
  /** of its needs (the bricks its density marked) */
  readonly key: object;
  readonly target: IsosurfaceTarget;
}

/**
 * What a request came to: skipped (an extraction again no longer current), alone (not batched: the caller's dense
 * density and extraction), or the extraction (its count incomplete where its bricks were short: extracted again)
 */
export type GaussianSurfaceOutcome =
  | { readonly skipped: true }
  | { readonly alone: true }
  | { readonly result: ArenaExtractionResult };

const Alone: GaussianSurfaceOutcome = { alone: true };

/**
 * The most cells along z of a batch's grid (its units stacked): its positions within f32's precision of a
 * thousandth of a cell, as a unit's own
 */
const MaxBatchCells = 16384;
/** The most bricks of a batch's grid: its bricks' flags, their prefix sum */
const MaxBatchBricks = 1 << 22;
/** The limits of a batch (a test's smaller) */
export const GaussianSurfaceBatchLimits = {
  /**
   * The most kept bricks of a batch: its scratch (16 bytes a cell) at most 128 MB. A unit whose grid has more is large
   * (`isLargeGaussianSurface`)
   */
  slots: 16384,
};
/** Headroom of a unit's bricks over what its last density marked, so small changes fit (and `getSegmentBrickSlack`) */
const Headroom = 1.1;

/**
 * What the last density of a key marked (its bricks in a batch, those of its neighbour's reach into its slab
 * included), and what at: other parameters take the upper bound (its slab's bricks)
 */
type Needs = { bricks: number; params: string };
const lastNeeds = new WeakMap<object, Needs>();

/** The batches per context, one at a time: a batch's scratch buffers are used until its extraction is recorded */
const queues = new WeakMap<ComputeContext, Promise<unknown>>();
function runExclusive<T>(compute: ComputeContext, fn: () => Promise<T>): Promise<T> {
  const previous = queues.get(compute) ?? Promise.resolve();
  const run = previous.then(fn, fn);
  queues.set(
    compute,
    run.catch(() => {}),
  );
  return run;
}

/**
 * The density of `request` and its isosurface in a batch (`run`, its members' requests collected): their densities
 * in bricks stacked along z (`computeGaussianDensityBricks`), extracted together; alone (the caller's) outside a batch,
 * but a large one, in bricks by itself (`computeLarge`)
 */
export function computeBatchedGaussianSurface(
  run: ComputeBatchRun | undefined,
  request: GaussianSurfaceRequest,
): Promise<GaussianSurfaceOutcome> {
  const { compute } = request.graphics;
  if (!run || run.size === 1) {
    return isLargeGaussianSurface(request)
      ? runExclusive(compute, () => computeLarge(request))
      : Promise.resolve(Alone);
  }
  return collectBatchRequest(run, BatchKey, request, computeBatch, (fn) => runExclusive(compute, fn));
}

const BatchKey = {};

type BatchEntry = BatchRequestEntry<GaussianSurfaceRequest, GaussianSurfaceOutcome>;
const settle = settleBatchRequest<GaussianSurfaceRequest, GaussianSurfaceOutcome>;

/** The parameters a batch's densities share: their grids' scale and the isolevel, and how their atoms are read */
function getParams({ density, smoothness }: GaussianSurfaceRequest) {
  return `${density.resolution} ${density.radiusFactor} ${smoothness} ${'packed' in density.atoms}`;
}

/** A batch's densities: those of the same parameters stacked by as many as a batch holds, the others alone */
async function computeBatch(entries: readonly BatchEntry[]) {
  const sets = new Map<string, BatchEntry[]>();
  for (const entry of entries) {
    const { target, density } = entry.request;
    if (target.isCurrent && !target.isCurrent()) entry.resolve({ skipped: true });
    else if (density.count === 0) entry.resolve(Alone);
    else {
      const params = getParams(entry.request);
      const list = sets.get(params);
      if (list) list.push(entry);
      else sets.set(params, [entry]);
    }
  }
  for (const list of sets.values()) {
    for (const chunk of chunkStacks(list)) {
      const [entry] = chunk.entries;
      if (chunk.entries.length > 1) await computeStacked(chunk);
      else if (isLargeGaussianSurface(entry.request)) await settle(entry, () => computeLarge(entry.request));
      else entry.resolve(Alone);
    }
  }
}

/**
 * The units' grids stacked along z: a unit's slab its grid's bricks and a gap beyond the furthest its atoms write and
 * mark below and above its grid (`gd-mark`), a unit's cells from its own atoms alone
 */
function getStack(requests: readonly Pick<GaussianSurfaceRequest, 'density' | 'smoothness'>[]) {
  const B = IsosurfaceBrickSize;
  const { resolution, radiusFactor } = requests[0].density;
  const { smoothness } = requests[0];
  let maxRadius = 0;
  let maxX = 1;
  let maxY = 1;
  for (const { density } of requests) {
    maxRadius = Math.max(maxRadius, density.maxRadius);
    maxX = Math.max(maxX, density.dim[0]);
    maxY = Math.max(maxY, density.dim[1]);
  }
  const { zRange } = getGaussianDensityReach(maxRadius, resolution, smoothness, radiusFactor);
  const gap = Math.ceil(zRange) + 3;
  const slabs = requests.map(({ density }) => Math.ceil((density.dim[2] + gap) / B));
  const bx = Math.ceil(maxX / B);
  const by = Math.ceil(maxY / B);
  return { maxRadius, slabs, bx, by };
}

/**
 * Whether the grid of `request` has more cells than a batch takes bricks of, few enough to be one of: about 200 MB of a
 * dense texture and what computes and extracts it. A smaller one alone is made of the texture, nothing read back before
 */
export function isLargeGaussianSurface(request: Pick<GaussianSurfaceRequest, 'density' | 'smoothness'>) {
  if (request.density.count === 0) return false;
  const { slabs, bx, by } = getStack([request]);
  const bricks = slabs[0] * bx * by;
  return (
    bricks > GaussianSurfaceBatchLimits.slots &&
    bricks <= MaxBatchBricks &&
    slabs[0] * IsosurfaceBrickSize <= MaxBatchCells
  );
}

/**
 * A large unit by itself in as many bricks as its atoms touch, counted first (`countGaussianDensityBricks`). Why: over
 * its whole grid the surface of the yeast cell's largest target took 2.8 GB while it was made, most of it no atom's;
 * by an estimate too few, it is drawn with holes till it is made again
 */
async function computeLarge(request: GaussianSurfaceRequest) {
  const { target } = request;
  const isSkipped = () => !!target.isCurrent && !target.isCurrent();
  if (isSkipped()) return { skipped: true } as const;
  const stacked = getStackedDensity([request]);
  const count = await countGaussianDensityBricks(request.graphics.compute, stacked.atoms, stacked.grid);
  if (isSkipped()) return { skipped: true } as const;
  if (count === undefined) return Alone;
  return new Promise<GaussianSurfaceOutcome>((resolve, reject) => {
    const entry: BatchEntry = { request, settled: false, resolve, reject };
    computeStacked({ entries: [entry], capacities: [count] }, stacked).catch(reject);
  });
}

type Chunk = { entries: BatchEntry[]; capacities: number[] };

/**
 * `list` in runs of units whose stacked grid is within `MaxBatchCells` and `MaxBatchBricks` and whose bricks are within
 * the batch's slots: a unit's bricks what its last density marked (with `Headroom` and slack), else its slab's
 */
function chunkStacks(list: BatchEntry[]) {
  const { slabs, bx, by } = getStack(list.map((e) => e.request));
  const chunks: Chunk[] = [];
  let chunk: Chunk = { entries: [], capacities: [] };
  let z = 0;
  let slots = 0;
  for (let i = 0; i < list.length; ++i) {
    const slab = slabs[i];
    const last = lastNeeds.get(list[i].request.key);
    const own = slab * bx * by;
    const capacity =
      last && last.params === getParams(list[i].request)
        ? Math.min(own, Math.ceil(last.bricks * Headroom) + getSegmentBrickSlack(last.bricks) + 1)
        : own;
    const over =
      (z + slab) * IsosurfaceBrickSize > MaxBatchCells ||
      (z + slab) * bx * by > MaxBatchBricks ||
      slots + capacity > GaussianSurfaceBatchLimits.slots;
    if (chunk.entries.length > 0 && over) {
      chunks.push(chunk);
      chunk = { entries: [], capacities: [] };
      z = 0;
      slots = 0;
    }
    chunk.entries.push(list[i]);
    chunk.capacities.push(capacity);
    z += slab;
    slots += capacity;
  }
  if (chunk.entries.length > 0) chunks.push(chunk);
  return chunks;
}

/**
 * The atoms of `densities` stacked, each grid's first cell at its `zs` (Å): packed ones to be read on the GPU, else
 * copied (all of one kind, `getParams`)
 */
function stackAtoms(
  densities: readonly GaussianDensityGridData[],
  zs: readonly number[],
  maxRadius: number,
): GaussianDensityBrickAtoms | GaussianDensityPackedAtoms {
  let count = 0;
  for (const d of densities) count += d.count;
  // quads placed as on a unit's own grid (`gd-accumulate`: by its box, not its resolution)
  const getQuadScale = ({ dim, box }: GaussianDensityGridData) =>
    [dim[0] / (box.max[0] - box.min[0]), dim[1] / (box.max[1] - box.min[1])] as const;

  const units: PackedAtomsUnit[] = [];
  const stores = new Set<PackedAtomStore | undefined>();
  densities.forEach((d, k) => {
    if (!('packed' in d.atoms)) return;
    units.push({ atoms: d.atoms.packed, min: d.box.min, z: zs[k], quadScale: getQuadScale(d) });
    stores.add(d.atoms.store);
  });
  if (units.length === densities.length) {
    // of several lists: one binding reads one store
    return { count, maxRadius, units, store: stores.size === 1 ? [...stores][0] : undefined };
  }

  const positions = new Float32Array(3 * count);
  const quads = new Float32Array(2 * count);
  const radii = new Float32Array(count);
  const groups = new Float32Array(count);
  let first = 0;
  densities.forEach((d, k) => {
    if ('packed' in d.atoms) throw new Error('expected atoms of one kind in a batch');
    const { count: n, box } = d;
    const p = d.atoms.positions;
    const dz = zs[k];
    const [qx, qy] = getQuadScale(d);
    for (let i = 0; i < n; ++i) {
      const x = p[3 * i] - box.min[0];
      const y = p[3 * i + 1] - box.min[1];
      positions[3 * (first + i)] = x;
      positions[3 * (first + i) + 1] = y;
      positions[3 * (first + i) + 2] = p[3 * i + 2] - box.min[2] + dz;
      quads[2 * (first + i)] = x * qx;
      quads[2 * (first + i) + 1] = y * qy;
    }
    radii.set(d.atoms.radii.subarray(0, n), first);
    groups.set(d.atoms.groups.subarray(0, n), first);
    first += n;
  });
  return { count, positions, quads, radii, groups, maxRadius };
}

/** The densities of `requests` as one: their atoms stacked along z, each unit's slab by its first brick (`origins`) */
function getStackedDensity(requests: readonly GaussianSurfaceRequest[]) {
  const B = IsosurfaceBrickSize;
  const { resolution, radiusFactor } = requests[0].density;
  const { maxRadius, slabs, bx, by } = getStack(requests);
  const origins: number[] = [];
  let z = 0;
  for (const slab of slabs) {
    origins.push(z);
    z += slab;
  }
  const atoms = stackAtoms(
    requests.map((r) => r.density),
    origins.map((o) => o * B * resolution),
    maxRadius,
  );
  const dim = Vec3.create(bx * B, by * B, z * B);
  return { atoms, grid: { dim, resolution, smoothness: requests[0].smoothness, radiusFactor }, slabs, origins, bx, by };
}

/**
 * The densities of `chunk` as one: their atoms stacked along z (`getStack`: a unit's grid at its slab's first brick),
 * a segment each (its slab's bricks); their isosurfaces extracted together (`extractIsosurfaces`), each unit's record
 * read back with its counts (its bricks marked and kept: short ones extracted again alone). Where the bricks exceed a
 * storage buffer, each alone. `stacked`: what `getStackedDensity` gives of them
 */
async function computeStacked(chunk: Chunk, stacked = getStackedDensity(chunk.entries.map((e) => e.request))) {
  const requests = chunk.entries.map((e) => e.request);
  const { graphics, smoothness } = requests[0];
  const { compute } = graphics;
  const { radiusFactor } = requests[0].density;
  const params = getParams(requests[0]);
  const { atoms, grid, slabs, origins, bx, by } = stacked;
  const segments: GaussianDensitySegment[] = origins.map((z, s) => ({
    brickStart: z * bx * by,
    brickEnd: (z + slabs[s]) * bx * by,
    capacity: chunk.capacities[s],
  }));
  let capacity = 0;
  for (const c of chunk.capacities) capacity += c;

  if (isTimingMode) graphics.timer.group('computeGaussianDensityBricks');
  let bricks: ReturnType<typeof computeGaussianDensityBricks>;
  try {
    bricks = computeGaussianDensityBricks(compute, atoms, grid, segments, Math.max(1, capacity));
  } finally {
    if (isTimingMode) graphics.timer.groupEnd('computeGaussianDensityBricks');
  }
  if (!bricks) {
    for (const entry of chunk.entries) entry.resolve(Alone);
    return;
  }
  const { table, args, metaSegments } = bricks.segments;
  const RecordBytes = MolecularSurfaceSegmentRecordBytes;
  const input = {
    kind: 'bricks',
    brickDim: bricks.brickDim,
    capacity: bricks.capacity,
    meta: bricks.meta,
    data: bricks.data,
    args: bricks.args,
    segments: { metaWord: metaSegments, count: requests.length },
  } as const;
  const units = requests.map((request, s) => ({
    segment: s,
    gridDim: request.density.dim,
    origin: Vec3.create(0, 0, origins[s]),
    transform: request.density.transform,
    target: request.target,
  }));
  const isoLevel = Math.exp(-smoothness) / radiusFactor;
  let extracted: ArenaExtractionResult[];
  try {
    extracted = await extractIsosurfaces(graphics, input, args, isoLevel, false, units, {
      buffer: table,
      stride: RecordBytes,
    });
  } catch (e) {
    for (const entry of chunk.entries) entry.reject(e);
    return;
  }
  for (let s = 0; s < requests.length; ++s) {
    const { key } = requests[s];
    // the record: its first kept slot, its kept and its marked bricks; short (kept fewer) extracted again alone
    const complete = extracted[s].alsoRead!.then((read) => {
      const words = new Uint32Array(read, 0, 3);
      lastNeeds.set(key, { bricks: words[2], params });
      return words[1] === words[2];
    });
    const count = Promise.all([extracted[s].count, complete]).then(([c, done]) =>
      done ? c : { ...c, inputIncomplete: true },
    );
    await settle(chunk.entries[s], async () => ({ result: { ...extracted[s], count } }));
  }
}
