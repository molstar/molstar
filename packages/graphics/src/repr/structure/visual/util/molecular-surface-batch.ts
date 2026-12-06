/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { isTimingMode } from '@molstar/core/util/debug';
import type { Mat4 } from '@molstar/core/math/linear-algebra';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import type { ComputeContext } from '@molstar/graphics/gl/compute';
import type { ComputeBatchRun } from '@molstar/graphics/gl/compute/batch';
import {
  computeMolecularSurfaceField,
  getMolecularSurfaceFieldUnfitReason,
  type MolecularSurfaceAtoms,
  type MolecularSurfaceFieldResult,
  type MolecularSurfaceGrid,
  type MolecularSurfaceSegment,
  MolecularSurfaceSegmentRecordBytes,
  runMolecularSurfaceExclusive,
} from '@molstar/graphics/gl/compute/molecular-surface';
import { IsosurfaceBrickSize } from '@molstar/graphics/gl/compute/marching-cubes/compute';
import type { ArenaExtractionResult } from '@molstar/graphics/gl/compute/marching-cubes/arena';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import {
  extractIsosurface,
  extractIsosurfaces,
  type IsosurfaceTarget,
} from '@molstar/graphics/geo/geometry/texture-mesh/compute-isosurface';
import { type BatchRequestEntry, collectBatchRequest, settleBatchRequest } from './batch-requests.js';

/** A unit's GPU field and the extraction of its isosurface into `target` */
export interface MolecularSurfaceFieldRequest {
  readonly graphics: GraphicsContext & { compute: ComputeContext };
  readonly atoms: MolecularSurfaceAtoms;
  readonly grid: MolecularSurfaceGrid;
  /** grid to model space */
  readonly transform: Mat4;
  readonly probeRadius: number;
  /** of its needs (`computeMolecularSurfaceField`) */
  readonly key: object;
  readonly target: IsosurfaceTarget;
}

/**
 * What a request came to: skipped (an extraction again no longer current), the GPU unable (`reason`: the CPU's field
 * then), or the extraction (its count incomplete where the field was short of a capacity: extracted again)
 */
export type MolecularSurfaceFieldOutcome =
  | { readonly skipped: true }
  | { readonly reason: string }
  | { readonly result: ArenaExtractionResult };

/**
 * The most cells along z of a batch's grid (its units stacked): its positions within f32's precision of a
 * thousandth of a cell, as a unit's own
 */
const MaxBatchCells = 16384;
/** The most bricks of a batch's grid: its bricks' flags, their prefix sum */
const MaxBatchBricks = 1 << 22;

/**
 * The field of `request` and its isosurface: of a batch (`run`, its members' requests collected) one field over all
 * of them (`computeMolecularSurfaceBatch`), else alone; after the fields queued before (`runMolecularSurfaceExclusive`)
 */
export function computeBatchedMolecularSurface(
  run: ComputeBatchRun | undefined,
  request: MolecularSurfaceFieldRequest,
): Promise<MolecularSurfaceFieldOutcome> {
  const { compute } = request.graphics;
  if (!run || run.size === 1) return runMolecularSurfaceExclusive(compute, () => computeAlone(request));
  return collectBatchRequest(run, BatchKey, request, computeBatch, (fn) => runMolecularSurfaceExclusive(compute, fn));
}

const BatchKey = {};

type BatchEntry = BatchRequestEntry<MolecularSurfaceFieldRequest, MolecularSurfaceFieldOutcome>;
const settle = settleBatchRequest<MolecularSurfaceFieldRequest, MolecularSurfaceFieldOutcome>;

/**
 * A batch's fields: those of one probe and resolution, not ruled out by their last fields
 * (`getMolecularSurfaceFieldUnfitReason`), stacked into one field (`computeStacked`) by as many as its grid holds;
 * the others alone
 */
async function computeBatch(entries: readonly BatchEntry[]) {
  const sets = new Map<string, BatchEntry[]>();
  const alone: BatchEntry[] = [];
  for (const entry of entries) {
    const { target, atoms, key, grid, probeRadius } = entry.request;
    if (target.isCurrent && !target.isCurrent()) entry.resolve({ skipped: true });
    else if (atoms.count === 0 || getMolecularSurfaceFieldUnfitReason(atoms, key, grid.resolution)) alone.push(entry);
    else {
      const set = `${probeRadius} ${grid.resolution}`;
      const list = sets.get(set);
      if (list) list.push(entry);
      else sets.set(set, [entry]);
    }
  }
  for (const list of sets.values()) {
    for (const chunk of chunkStacks(list)) {
      if (chunk.length === 1) await settle(chunk[0], () => computeAlone(chunk[0].request));
      else await computeStacked(chunk);
    }
  }
  for (const entry of alone) await settle(entry, () => computeAlone(entry.request));
}

/** The units' grids stacked along z: a unit's slab its grid's bricks and a gap no atom reaches across */
function getStack(requests: readonly MolecularSurfaceFieldRequest[]) {
  const B = IsosurfaceBrickSize;
  const { resolution } = requests[0].grid;
  const probeRadius = requests[0].probeRadius;
  let maxSas = 0;
  let maxX = 1;
  let maxY = 1;
  for (const { atoms, grid } of requests) {
    for (let i = 0, il = atoms.count; i < il; ++i) maxSas = Math.max(maxSas, atoms.radii[i]);
    maxX = Math.max(maxX, grid.dim[0]);
    maxY = Math.max(maxY, grid.dim[1]);
  }
  // beyond the furthest any atom writes (its SAS radius, the probe and the band's cells: `computeMolecularSurfaceField`'s
  // footprints) and twice the SAS radius (no neighbours across): a unit's cells from its own atoms alone
  const gap = Math.ceil((2 * maxSas + probeRadius + 4 * resolution) / resolution) + 2;
  const slabs = requests.map(({ grid }) => Math.ceil((grid.dim[2] + gap) / B));
  const bx = Math.ceil(maxX / B);
  const by = Math.ceil(maxY / B);
  return { gap, slabs, bx, by };
}

/** `list` in runs of units whose stacked grid is within `MaxBatchCells` and `MaxBatchBricks` */
function chunkStacks(list: BatchEntry[]) {
  const { slabs, bx, by } = getStack(list.map((e) => e.request));
  const chunks: BatchEntry[][] = [];
  let chunk: BatchEntry[] = [];
  let z = 0;
  for (let i = 0; i < list.length; ++i) {
    const slab = slabs[i];
    const over = (z + slab) * IsosurfaceBrickSize > MaxBatchCells || (z + slab) * bx * by > MaxBatchBricks;
    if (chunk.length > 0 && over) {
      chunks.push(chunk);
      chunk = [];
      z = 0;
    }
    chunk.push(list[i]);
    z += slab;
  }
  if (chunk.length > 0) chunks.push(chunk);
  return chunks;
}

/**
 * The fields of `chunk` as one: their atoms stacked along z (`getStack`: a unit's grid at its slab's first brick, its
 * cells those of its own field), a segment each (`MolecularSurfaceSegment`: its atoms, its slab's bricks, its key);
 * their isosurfaces extracted together (`extractIsosurfaces`: each unit from its segment's bricks), each unit's record
 * read back with its counts (its check). Where the GPU can't compute them together, each alone
 */
async function computeStacked(chunk: readonly BatchEntry[]) {
  const requests = chunk.map((e) => e.request);
  const { graphics, probeRadius } = requests[0];
  const { compute } = graphics;
  const { resolution } = requests[0].grid;
  const B = IsosurfaceBrickSize;
  const { slabs, bx, by } = getStack(requests);
  let total = 0;
  for (const { atoms } of requests) total += atoms.count;
  const positions = new Float32Array(3 * total);
  const radii = new Float32Array(total);
  const groups = new Float32Array(total);
  const segments: MolecularSurfaceSegment[] = [];
  const origins: number[] = [];
  let first = 0;
  let z = 0;
  for (let s = 0; s < requests.length; ++s) {
    const { atoms, grid, key } = requests[s];
    const n = atoms.count;
    // a unit's grid's first cell at its slab's first brick
    const dz = z * B * resolution;
    for (let i = 0; i < n; ++i) {
      positions[3 * (first + i)] = atoms.positions[3 * i] - grid.min[0];
      positions[3 * (first + i) + 1] = atoms.positions[3 * i + 1] - grid.min[1];
      positions[3 * (first + i) + 2] = atoms.positions[3 * i + 2] - grid.min[2] + dz;
    }
    radii.set(atoms.radii, first);
    groups.set(atoms.groups.subarray(0, n), first);
    segments.push({ first, count: n, key, brickStart: z * bx * by, brickEnd: (z + slabs[s]) * bx * by });
    origins.push(z);
    first += n;
    z += slabs[s];
  }
  const grid: MolecularSurfaceGrid = { min: Vec3.create(0, 0, 0), dim: Vec3.create(bx * B, by * B, z * B), resolution };

  if (isTimingMode) graphics.timer.group('createMolecularSurfaceTextureMesh');
  let field: MolecularSurfaceFieldResult;
  try {
    field = computeMolecularSurfaceField(
      compute,
      { count: total, positions, radii, groups },
      grid,
      probeRadius,
      undefined,
      { bricks: true, segments },
    );
  } finally {
    if (isTimingMode) graphics.timer.groupEnd('createMolecularSurfaceTextureMesh');
  }
  if (!field.ok || !field.segments || !field.bricks) {
    for (const entry of chunk) await settle(entry, () => computeAlone(entry.request));
    return;
  }
  const { bricks } = field;
  const { table, args, metaSegments, checks, provide } = field.segments;
  const RecordBytes = MolecularSurfaceSegmentRecordBytes;
  const input = { kind: 'bricks', ...bricks, segments: { metaWord: metaSegments, count: chunk.length } } as const;
  const units = requests.map((request, s) => ({
    segment: s,
    gridDim: request.grid.dim,
    origin: Vec3.create(0, 0, origins[s]),
    transform: request.transform,
    target: request.target,
  }));
  let extracted: ArenaExtractionResult[];
  try {
    extracted = await extractIsosurfaces(graphics, input, args, 0, false, units, {
      buffer: table,
      stride: RecordBytes,
    });
  } catch (e) {
    for (let s = 0; s < chunk.length; ++s) {
      // the record read on its own: the unit's needs still recorded
      provide(s, table.readAsync(RecordBytes * s, RecordBytes));
      chunk[s].reject(e);
    }
    return;
  }
  for (let s = 0; s < chunk.length; ++s) {
    provide(s, extracted[s].alsoRead!);
    const count = Promise.all([extracted[s].count, checks[s]]).then(([c, { complete }]) =>
      complete ? c : { ...c, inputIncomplete: true },
    );
    chunk[s].resolve({ result: { ...extracted[s], count } });
  }
}

/** The field of `request` alone and its isosurface's commands (in the queue: `runMolecularSurfaceExclusive`) */
async function computeAlone(request: MolecularSurfaceFieldRequest): Promise<MolecularSurfaceFieldOutcome> {
  const { graphics, atoms, grid, transform, probeRadius, key, target } = request;
  const { compute } = graphics;
  // an extraction again waited for the fields queued before it: a newer one of the mesh makes it stale
  if (target.isCurrent && !target.isCurrent()) return { skipped: true };
  // its passes timed (timing mode): the field records its commands without awaiting, in one timer group (a group open
  // across an await takes in the groups others open meanwhile)
  if (isTimingMode) graphics.timer.group('createMolecularSurfaceTextureMesh');
  let field: MolecularSurfaceFieldResult;
  try {
    field = computeMolecularSurfaceField(compute, atoms, grid, probeRadius, undefined, {
      key,
      bricks: true,
      deferCheckRead: true,
    });
  } finally {
    if (isTimingMode) graphics.timer.groupEnd('createMolecularSurfaceTextureMesh');
  }
  if (!field.ok) return { reason: field.reason };
  const bricks = { kind: 'bricks', ...field.bricks! } as const;
  const { checkRead } = field;
  let extracted: ArenaExtractionResult;
  try {
    extracted = await extractIsosurface(graphics, bricks, grid.dim, 0, transform, false, target, checkRead);
  } catch (e) {
    // the check read on its own: the field's needs still recorded
    checkRead?.provide(checkRead.buffer.readAsync(0, checkRead.byteLength));
    throw e;
  }
  if (checkRead) checkRead.provide(extracted.alsoRead!);
  const count = Promise.all([extracted.count, field.check]).then(([c, { complete }]) =>
    complete ? c : { ...c, inputIncomplete: true },
  );
  return { result: { ...extracted, count } };
}
