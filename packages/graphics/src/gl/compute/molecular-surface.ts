/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Box3D } from '@molstar/core/math/geometry';
import { Vec3, Vec4 } from '@molstar/core/math/linear-algebra';
import { ValueCell } from '@molstar/core/util';
import {
  type ComputeContext,
  type ComputeKernel,
  KernelCode,
  type KernelRequest,
  type KernelSchema,
  type StorageBuffer,
  StorageBufferSpec,
  StorageTextureSpec,
} from '../compute.js';
import { DefineSpec, UniformSpec } from '../renderable/schema.js';
import type { Texture } from '../texture.js';
import { createPrefixSum, getDispatchSize, type PrefixSum, PrefixSumKernels } from './prefix-sum.js';
import { KeptKernels } from './kept-kernels.js';
import { getScratchBuffer } from './scratch.js';
import type { PackedAtomStore } from './packed-atoms.js';
import { GatherAtomsKernel, GatherAtomsSchema, type PackedAtomsUnit, writePackedAtoms } from './packed-atoms-gather.js';
// the kernels' WGSL, registered there: bundled only with the GPU molecular surface
import '../extend/molecular-surface.wgsl-programs.js';

/**
 * The exact molecular surface field (SES) with compute kernels, as `calcMolecularSurface` computes it on the CPU: the
 * distance to the SAS from its exposed sphere patches (`ses-atoms`), and from the exposed arcs and SAS intersection
 * points of the circles where two SAS spheres meet (`ses-circles` finds them, `ses-arcs` and `ses-points` write them),
 * the least per cell by atomics. The same kernels then write each cell's owner where its value is theirs, and
 * `ses-write` the field `d − r_p` (the surface at 0) and the owner's group into an rgba fp16 3d texture. The atoms'
 * neighbour lists are built with kernels too: the atoms sorted by coarse cell (`ses-bin`, a prefix sum, `ses-scatter`),
 * each atom's neighbours counted (`ses-neighbour-count`), offset (a prefix sum) and written (`ses-neighbour-fill`).
 */

export const SesBinKernel = KernelCode('ses-bin', [64]);
export const SesScatterKernel = KernelCode('ses-scatter', [64]);
export const SesNeighbourCountKernel = KernelCode('ses-neighbour-count', [64]);
export const SesNeighbourFillKernel = KernelCode('ses-neighbour-fill', [64]);
export const SesAtomsKernel = KernelCode('ses-atoms', [64]);
export const SesCirclesKernel = KernelCode('ses-circles', [64]);
export const SesArcsKernel = KernelCode('ses-arcs', [64]);
export const SesPointsKernel = KernelCode('ses-points', [64]);
export const SesWriteKernel = KernelCode('ses-write', [4, 4, 4]);
export const SesMarkAtomsKernel = KernelCode('ses-mark-atoms', [64]);
export const SesMarkArcsKernel = KernelCode('ses-mark-arcs', [64]);
export const SesMarkPointsKernel = KernelCode('ses-mark-points', [64]);
export const SesBrickSlotsKernel = KernelCode('ses-brick-slots', [64]);
export const SesBrickWriteKernel = KernelCode('ses-brick-write', [64]);
export const SesBrickArgsKernel = KernelCode('ses-brick-args', [1]);
export const SesBrickKeptKernel = KernelCode('ses-brick-kept', [64]);
export const SesBrickBasesKernel = KernelCode('ses-brick-bases', [64]);
export const SesBrickSegmentSlotsKernel = KernelCode('ses-brick-segment-slots', [64]);
export const SesBrickSegmentsKernel = KernelCode('ses-brick-segments', [64]);
export const SesCandidateArgsKernel = KernelCode('ses-candidate-args', [1]);

const GridUniforms = {
  uGridDim: UniformSpec('iv3'),
  uGridMin: UniformSpec('v3'),
  uResolution: UniformSpec('f'),
  /** columns per side of a primitive's box */
  uFootprint: UniformSpec('i'),
};

/** With `dBricks`, cells stored by brick (`cellSlot` in the kernels): those of bricks not kept skipped */
const BrickBindings = {
  dBricks: DefineSpec('boolean'),
  uBrickDim: UniformSpec('iv3'),
  /** the kept and marked bricks' counts, then per brick its slot plus one (0 not kept), then per slot its brick */
  brickMeta: StorageBufferSpec('u32', 'read'),
};

const CellUniforms = {
  /** the coarse grid of the neighbour search */
  uCellMin: UniformSpec('v3'),
  uCellSize: UniformSpec('f'),
  uCellDim: UniformSpec('iv3'),
  uCount: UniformSpec('i'),
};

export const SesBinSchema = {
  ...CellUniforms,
  atoms: StorageBufferSpec('vec4<f32>', 'read'),
  cellCounts: StorageBufferSpec('atomic<u32>', 'read-write'),
  atomCell: StorageBufferSpec('u32', 'read-write'),
  atomRank: StorageBufferSpec('u32', 'read-write'),
};

export const SesScatterSchema = {
  uCount: UniformSpec('i'),
  atomCell: StorageBufferSpec('u32', 'read'),
  atomRank: StorageBufferSpec('u32', 'read'),
  cellStarts: StorageBufferSpec('u32', 'read'),
  sorted: StorageBufferSpec('u32', 'read-write'),
};

const NeighbourSearch = {
  ...CellUniforms,
  atoms: StorageBufferSpec('vec4<f32>', 'read'),
  cellStarts: StorageBufferSpec('u32', 'read'),
  cellCounts: StorageBufferSpec('u32', 'read'),
  sorted: StorageBufferSpec('u32', 'read'),
};

export const SesNeighbourCountSchema = {
  ...NeighbourSearch,
  nbCount: StorageBufferSpec('u32', 'read-write'),
  /** the most neighbours of an atom in the fourth */
  counters: StorageBufferSpec('atomic<u32>', 'read-write'),
};

export const SesNeighbourFillSchema = {
  ...NeighbourSearch,
  uCapacity: UniformSpec('i'),
  nbOffsets: StorageBufferSpec('u32', 'read'),
  nbIndices: StorageBufferSpec('u32', 'read-write'),
  /** the atom of each entry */
  nbAtom: StorageBufferSpec('u32', 'read-write'),
};

/** The owner of a cell where its value is the primitive's: `uPass` 0 the values, 1 the SAS distance's, 2 the field's */
export const SesAtomsSchema = {
  ...GridUniforms,
  ...BrickBindings,
  uCount: UniformSpec('i'),
  uBand: UniformSpec('f'),
  /** deeper than it a face is not written */
  uTube: UniformSpec('f'),
  /** the level: the owner pass (2) only within a cell of it */
  uProbeRadius: UniformSpec('f'),
  uPass: UniformSpec('i'),
  /** centre and SAS radius */
  atoms: StorageBufferSpec('vec4<f32>', 'read'),
  nbOffsets: StorageBufferSpec('u32', 'read'),
  nbIndices: StorageBufferSpec('u32', 'read'),
  sas: StorageBufferSpec('atomic<u32>', 'read-write'),
  dist: StorageBufferSpec('atomic<u32>', 'read-write'),
  owner: StorageBufferSpec('u32', 'read-write'),
  /** the circles' flags (1 a circle, 2 an exposed arc): a buried atom has no face */
  atomFlags: StorageBufferSpec('u32', 'read'),
};

export const SesCirclesSchema = {
  uCount: UniformSpec('i'),
  /** neighbour entries written: a thread each */
  uCapacity: UniformSpec('i'),
  uArcCapacity: UniformSpec('i'),
  uPointCapacity: UniformSpec('i'),
  atoms: StorageBufferSpec('vec4<f32>', 'read'),
  nbOffsets: StorageBufferSpec('u32', 'read'),
  nbIndices: StorageBufferSpec('u32', 'read'),
  nbAtom: StorageBufferSpec('u32', 'read'),
  arcs: StorageBufferSpec('vec4<u32>', 'read-write'),
  points: StorageBufferSpec('vec4<u32>', 'read-write'),
  /**
   * arcs, points, 1 where a circle had more gaps than the kernel's segments hold, the most neighbours of an atom, the
   * most neighbours a circle met
   */
  counters: StorageBufferSpec('atomic<u32>', 'read-write'),
  /** per atom: 1 a circle, 2 an exposed arc */
  atomFlags: StorageBufferSpec('atomic<u32>', 'read-write'),
};

export const SesBrickWriteSchema = {
  /** the kept bricks first (`ses-brick-args`) */
  brickMeta: StorageBufferSpec('u32', 'read'),
  /** the reserved slots' cells: the groups follow the values */
  uCells: UniformSpec('i'),
  uProbeRadius: UniformSpec('f'),
  uClamp: UniformSpec('f'),
  sas: StorageBufferSpec('u32', 'read'),
  /** the field's keys, then its values (f32), and the groups plus one after them */
  dist: StorageBufferSpec('u32', 'read-write'),
  owner: StorageBufferSpec('u32', 'read'),
  groups: StorageBufferSpec('f32', 'read'),
};

/** Cells a side of a brick of the band, and of the boxes its marks are tested on (`ses-mark-*`) */
export const BrickSize = 8;
const BoxSize = 4;

const MarkUniforms = {
  uGridMin: UniformSpec('v3'),
  uResolution: UniformSpec('f'),
  /** test boxes per axis */
  uBoxDim: UniformSpec('iv3'),
  /** bricks per axis */
  uBrickDim: UniformSpec('iv3'),
  /** box columns per side of a candidate's box */
  uFootprint: UniformSpec('i'),
  uCount: UniformSpec('i'),
  /** the values the marching cubes read: `[r_p − 2h, r_p + 2h]` of the distance */
  uWindow: UniformSpec('v2'),
  /** half a test box's diagonal */
  uBoxRadius: UniformSpec('f'),
  atoms: StorageBufferSpec('vec4<f32>', 'read'),
  brickFlags: StorageBufferSpec('u32', 'read-write'),
};

export const SesMarkAtomsSchema = { ...MarkUniforms, atomFlags: StorageBufferSpec('u32', 'read') };
/** The arcs or points found: at most `uCount` (the capacity) of the circles' counters' slot `uCountSlot` */
const CandidateCount = {
  uCountSlot: UniformSpec('i'),
  counts: StorageBufferSpec('u32', 'read'),
};

export const SesMarkArcsSchema = { ...MarkUniforms, ...CandidateCount, arcs: StorageBufferSpec('vec4<u32>', 'read') };
export const SesMarkPointsSchema = {
  ...MarkUniforms,
  ...CandidateCount,
  points: StorageBufferSpec('vec4<u32>', 'read'),
};

export const SesCandidateArgsSchema = {
  uArcCapacity: UniformSpec('i'),
  uPointCapacity: UniformSpec('i'),
  /** columns a candidate: the field's arcs, its points, the marks' arcs, their points */
  uColumns: UniformSpec('iv4'),
  /** the circles' counters: arcs, points */
  counts: StorageBufferSpec('u32', 'read'),
  /** 4 indirect dispatches of 3 u32 */
  candidateArgs: StorageBufferSpec('u32', 'read-write'),
};
export const SesBrickSlotsSchema = {
  uCount: UniformSpec('i'),
  /** slots reserved */
  uCapacity: UniformSpec('i'),
  brickFlags: StorageBufferSpec('u32', 'read'),
  brickStarts: StorageBufferSpec('u32', 'read'),
  /** from 2 per brick its slot plus one (0 not kept), then per slot its brick */
  brickMeta: StorageBufferSpec('u32', 'read-write'),
};

export const SesBrickArgsSchema = {
  /** bricks of the grid */
  uCount: UniformSpec('i'),
  uCapacity: UniformSpec('i'),
  brickStarts: StorageBufferSpec('u32', 'read'),
  /** the kept and marked bricks' counts in its first two */
  brickMeta: StorageBufferSpec('u32', 'read-write'),
  brickArgs: StorageBufferSpec('u32', 'read-write'),
};

/** Per segment of a batch its first brick of the grid, the end of its bricks and its slots (3 u32) */
const SegmentBricks = {
  uSegments: UniformSpec('i'),
  /** where the segments' slots start in `brickMeta` (after the active list) */
  uMetaSegments: UniformSpec('i'),
  segmentBricks: StorageBufferSpec('u32', 'read'),
};

export const SesBrickKeptSchema = {
  ...SegmentBricks,
  brickStarts: StorageBufferSpec('u32', 'read'),
  /** per segment its kept bricks, a last 0 */
  segmentKept: StorageBufferSpec('u32', 'read-write'),
};

export const SesBrickBasesSchema = {
  ...SegmentBricks,
  /** bricks of the grid */
  uCount: UniformSpec('i'),
  /** the prefix sum of `segmentKept` */
  segmentStarts: StorageBufferSpec('u32', 'read'),
  brickStarts: StorageBufferSpec('u32', 'read'),
  brickMeta: StorageBufferSpec('u32', 'read-write'),
  brickArgs: StorageBufferSpec('u32', 'read-write'),
};

export const SesBrickSegmentSlotsSchema = {
  ...SegmentBricks,
  uCount: UniformSpec('i'),
  brickFlags: StorageBufferSpec('u32', 'read'),
  brickStarts: StorageBufferSpec('u32', 'read'),
  brickMeta: StorageBufferSpec('u32', 'read-write'),
};

export const SesBrickSegmentsSchema = {
  ...SegmentBricks,
  /** the atoms: their neighbour total in `nbOffsets` after them */
  uAtoms: UniformSpec('i'),
  brickStarts: StorageBufferSpec('u32', 'read'),
  brickMeta: StorageBufferSpec('u32', 'read-write'),
  counters: StorageBufferSpec('u32', 'read'),
  nbOffsets: StorageBufferSpec('u32', 'read'),
  /** per segment its record (`MolecularSurfaceSegmentRecordBytes`) */
  segments: StorageBufferSpec('u32', 'read-write'),
  /** per segment the indirect dispatch of its extraction (3 u32) */
  segmentArgs: StorageBufferSpec('u32', 'read-write'),
};

const PrimitiveSchema = {
  ...GridUniforms,
  ...BrickBindings,
  ...CandidateCount,
  uCount: UniformSpec('i'),
  uTube: UniformSpec('f'),
  /** the level: the owner pass (2) only within a cell of it */
  uProbeRadius: UniformSpec('f'),
  uPass: UniformSpec('i'),
  atoms: StorageBufferSpec('vec4<f32>', 'read'),
  sas: StorageBufferSpec('atomic<u32>', 'read-write'),
  dist: StorageBufferSpec('atomic<u32>', 'read-write'),
  owner: StorageBufferSpec('u32', 'read-write'),
};

export const SesArcsSchema = { ...PrimitiveSchema, arcs: StorageBufferSpec('vec4<u32>', 'read') };
export const SesPointsSchema = { ...PrimitiveSchema, points: StorageBufferSpec('vec4<u32>', 'read') };

export const SesWriteSchema = {
  uGridDim: UniformSpec('iv3'),
  uProbeRadius: UniformSpec('f'),
  /** the field's values are clamped to ± this */
  uClamp: UniformSpec('f'),
  sas: StorageBufferSpec('u32', 'read'),
  dist: StorageBufferSpec('u32', 'read'),
  owner: StorageBufferSpec('u32', 'read'),
  groups: StorageBufferSpec('f32', 'read'),
  outField: StorageTextureSpec('rgba', 'fp16', '3d', 'write'),
};

/** The kernels of `computeMolecularSurfaceField`, see `ComputeContext.prepareKernels` */
export const MolecularSurfaceKernels: readonly KernelRequest[] = [
  ...PrefixSumKernels,
  { code: SesBinKernel, schema: SesBinSchema },
  { code: SesScatterKernel, schema: SesScatterSchema },
  { code: SesNeighbourCountKernel, schema: SesNeighbourCountSchema },
  { code: SesNeighbourFillKernel, schema: SesNeighbourFillSchema },
  { code: SesAtomsKernel, schema: SesAtomsSchema, defines: { dBricks: true } },
  { code: SesCirclesKernel, schema: SesCirclesSchema },
  { code: SesArcsKernel, schema: SesArcsSchema, defines: { dBricks: true } },
  { code: SesPointsKernel, schema: SesPointsSchema, defines: { dBricks: true } },
  { code: SesMarkAtomsKernel, schema: SesMarkAtomsSchema },
  { code: SesMarkArcsKernel, schema: SesMarkArcsSchema },
  { code: SesMarkPointsKernel, schema: SesMarkPointsSchema },
  { code: SesBrickSlotsKernel, schema: SesBrickSlotsSchema },
  { code: SesBrickWriteKernel, schema: SesBrickWriteSchema },
  { code: SesBrickArgsKernel, schema: SesBrickArgsSchema },
  { code: SesBrickKeptKernel, schema: SesBrickKeptSchema },
  { code: SesBrickBasesKernel, schema: SesBrickBasesSchema },
  { code: SesBrickSegmentSlotsKernel, schema: SesBrickSegmentSlotsSchema },
  { code: SesBrickSegmentsKernel, schema: SesBrickSegmentsSchema },
  { code: SesCandidateArgsKernel, schema: SesCandidateArgsSchema },
];

/**
 * The kernels of the dense field (`computeMolecularSurfaceField` without `bricks`: the tests' reference), beyond
 * `MolecularSurfaceKernels`: not prepared for the representation, which uses the bricks (fewer pipelines to compile)
 */
export const MolecularSurfaceDenseKernels: readonly KernelRequest[] = [
  { code: SesAtomsKernel, schema: SesAtomsSchema, defines: { dBricks: false } },
  { code: SesArcsKernel, schema: SesArcsSchema, defines: { dBricks: false } },
  { code: SesPointsKernel, schema: SesPointsSchema, defines: { dBricks: false } },
  { code: SesWriteKernel, schema: SesWriteSchema },
];

export function isComputeMolecularSurfaceSupported(compute: ComputeContext | undefined): compute is ComputeContext {
  return !!compute && MolecularSurfaceKernels.every((k) => compute.isKernelSupported(k.code, k.schema));
}

/** The work queued per context: one field and its isosurface at a time (their buffers are shared) */
const queues = new WeakMap<ComputeContext, Promise<unknown>>();

/**
 * Runs `fn` after the molecular surface work queued before on `compute`: a field and what reads its buffers or texture
 * (an isosurface's commands), recorded before the next field clears them
 */
export function runMolecularSurfaceExclusive<T>(compute: ComputeContext, fn: () => Promise<T>): Promise<T> {
  const previous = queues.get(compute) ?? Promise.resolve();
  const run = previous.then(fn, fn);
  queues.set(
    compute,
    run.catch(() => {}),
  );
  return run;
}

/**
 * What the last field of `key` (an object of the caller's, e.g. a visual's, kept across a trajectory's frames) needed
 * per atom (neighbour entries, arcs, points, bricks) and the most neighbours of an atom and of a circle: the next
 * field's capacities, with `Headroom` (rescaled where the radii or the resolution changed). A trajectory's frames (the
 * same atoms, moved a little) then fit the first time
 */
type Needs = {
  neighbours: number;
  arcs: number;
  points: number;
  maxNeighbours: number;
  maxHits: number;
  bricks?: number;
  /**
   * the bricks per atom of the key's unit in a batch (a segment, `ses-brick-segments`): more than alone (its atoms mark
   * bricks beyond its grid, in its slab), kept apart (an extraction again alone does not shrink them)
   */
  stackedBricks?: number;
  /** a circle had more gaps than the circle kernel's segments hold: the next field on the CPU, unless rescaled */
  overflowed: boolean;
  /** more bricks marked than a storage buffer holds: as `overflowed` */
  bandTooLarge: boolean;
  /** what they were measured at: a field of other radii or resolution rescales them */
  meanRadius: number;
  resolution: number;
};
const lastNeeds = new WeakMap<object, Needs>();
const Headroom = 1.1;
/** Headroom of needs rescaled to other radii or another resolution */
const RescaledHeadroom = 1.5;
/**
 * Kept bricks of a first field, per atom and `1 / resolution²` (the band's area per brick face): measured 0.12–0.25 on
 * 7qpd and 0.17 on 1cbs; short ones are computed again with their count
 */
export const BricksPerAtomResolutionSq = 0.3;

/** Per-dimension dispatch limit of the WebGPU core */
const MaxWorkgroups = 65535;

export interface MolecularSurfaceAtoms {
  count: number;
  /** xyz per atom */
  positions: Float32Array;
  /** SAS radii: the van der Waals radius plus the probe radius */
  radii: Float32Array;
  groups: Float32Array;
}

/** As `MolecularSurfaceAtoms`, of units of packed atoms (their radii the SAS ones): decoded on the GPU */
export interface PackedMolecularSurfaceAtoms {
  count: number;
  units: readonly PackedMolecularSurfaceUnit[];
  /** where the units' atoms are kept on the GPU; without, or without room there, uploaded for this field */
  store: PackedAtomStore | undefined;
}

/** What is read of the atoms on the CPU, told instead */
export interface PackedMolecularSurfaceUnit extends PackedAtomsUnit {
  /** around its positions, not placed (`min`, `z`) */
  readonly box: Box3D;
  /** of its SAS radii */
  readonly maxRadius: number;
  readonly meanRadius: number;
}

/** The largest SAS radius of `atoms` */
export function getMolecularSurfaceMaxRadius(atoms: MolecularSurfaceAtoms | PackedMolecularSurfaceAtoms) {
  let max = 0;
  if ('units' in atoms) for (const unit of atoms.units) max = Math.max(max, unit.maxRadius);
  else for (let i = 0; i < atoms.count; ++i) max = Math.max(max, atoms.radii[i]);
  return max;
}

export interface MolecularSurfaceGrid {
  /** position of the first cell */
  min: Vec3;
  dim: Vec3;
  resolution: number;
}

export type MolecularSurfaceFieldResult =
  | {
      ok: true;
      /** read back afterwards (nothing waits for it before the field's and its isosurface's commands are recorded) */
      check: Promise<MolecularSurfaceFieldCheck>;
      /**
       * with `deferCheckRead`: what the check reads (`byteLength` bytes of `buffer`, kept until the next field), read
       * by the caller with its own readback (one map a surface, not two: a structure of many units) and handed to
       * `provide`; `check` waits for it
       */
      checkRead?: {
        readonly buffer: StorageBuffer;
        readonly byteLength: number;
        readonly provide: (read: Promise<ArrayBuffer>) => void;
      };
      /**
       * the per-cell keys of the SAS distance and the field, and the owner (atom index + 1), valid until the next field:
       * by grid index, or with `bricks` by slot (`slot · BrickSize³` plus the cell's index in its brick, x fastest),
       * `dist` then holding the values and groups (`MolecularSurfaceBricks.data`)
       */
      buffers: { sas: StorageBuffer; dist: StorageBuffer; owner: StorageBuffer };
      /** with `bricks`: the band's bricks (`BrickSize`³ cells) */
      bricks?: MolecularSurfaceBricks;
      /** with `segments`: theirs (`MolecularSurfaceSegments`) */
      segments?: MolecularSurfaceSegments;
    }
  | { ok: false; reason: string };

/**
 * What a field found, read back after it: `complete` false where a capacity reserved for it was short (the neighbour
 * lists, the circle kernel's neighbours, the arcs, the points, the bricks), the field then to be computed again: the
 * next field of its key reserves what this one needed
 */
export type MolecularSurfaceFieldCheck = {
  complete: boolean;
  arcCount: number;
  pointCount: number;
  /** the most neighbours of an atom */
  maxNeighbours: number;
  /** the most neighbours a circle met */
  maxHits: number;
  /** with `bricks`, all marked (more than kept where short) */
  markedBricks: number;
};

/**
 * The segments of a batch's field: per segment its record (`table`: `MolecularSurfaceSegmentRecordBytes` from
 * `s · MolecularSurfaceSegmentRecordBytes`, its first kept slot and its kept bricks first: the extraction's
 * `IsosurfaceBrickSegment`) and its extraction's indirect dispatch (`args`, from `12 s`); the record read back by the
 * caller (with its extraction's counts) and handed to `provide`, its check (`checks`) then
 */
export type MolecularSurfaceSegments = {
  readonly table: StorageBuffer;
  readonly args: StorageBuffer;
  /** where the segments' kept slots start in the bricks' `meta` (2 u32 a segment) */
  readonly metaSegments: number;
  readonly checks: readonly Promise<MolecularSurfaceFieldCheck>[];
  readonly provide: (s: number, read: Promise<ArrayBuffer>) => void;
};

/** The bricks of the band the marching cubes read (the `bricks` input of `extractArenaIsosurface`); valid until the next field */
export type MolecularSurfaceBricks = {
  brickDim: Vec3;
  /** slots reserved: marked bricks beyond them were left out (the check's `complete` false) */
  capacity: number;
  /**
   * the kept bricks (at most `capacity`) and all marked, then per brick of the grid (x fastest) its slot plus one (0
   * not kept), then per slot its brick (u32)
   */
  meta: StorageBuffer;
  /**
   * per kept cell (by slot: `slot · BrickSize³` plus its index in the brick, x fastest) the field `d − r_p` (f32 bits,
   * the surface at 0), then from `capacity · BrickSize³` the cells' groups plus one (0 none)
   */
  data: StorageBuffer;
  /** the indirect dispatch of 8 workgroups a kept brick */
  args: StorageBuffer;
};

/** The prefix sums per context, kept (their level buffers grow) */
const prefixSums = new WeakMap<ComputeContext, PrefixSum>();
function getPrefixSum(compute: ComputeContext) {
  let p = prefixSums.get(compute);
  if (!p) {
    p = createPrefixSum(compute, MaxWorkgroups);
    prefixSums.set(compute, p);
  }
  return p;
}

/**
 * The coarse grid of the neighbour search: cells of at least twice the largest SAS radius (a neighbour is in the 27
 * cells around an atom), larger where the atoms are sparse (not many more cells than atoms)
 */
function getCellGrid(atoms: MolecularSurfaceAtoms | PackedMolecularSurfaceAtoms) {
  const n = atoms.count;
  const min = Vec3.create(Infinity, Infinity, Infinity);
  const max = Vec3.create(-Infinity, -Infinity, -Infinity);
  if ('units' in atoms) {
    for (const unit of atoms.units) {
      for (let k = 0; k < 3; ++k) {
        const d = (k === 2 ? unit.z : 0) - unit.min[k];
        min[k] = Math.min(min[k], unit.box.min[k] + d);
        max[k] = Math.max(max[k], unit.box.max[k] + d);
      }
    }
  } else {
    for (let i = 0; i < n; ++i) {
      for (let k = 0; k < 3; ++k) {
        const v = atoms.positions[3 * i + k];
        if (v < min[k]) min[k] = v;
        if (v > max[k]) max[k] = v;
      }
    }
  }
  const maxRadius = getMolecularSurfaceMaxRadius(atoms);
  if (n === 0) {
    Vec3.set(min, 0, 0, 0);
    Vec3.set(max, 0, 0, 0);
  }
  let size = Math.max(2 * maxRadius, 1e-3);
  const dim = Vec3();
  for (;;) {
    for (let k = 0; k < 3; ++k) dim[k] = Math.floor((max[k] - min[k]) / size) + 1;
    if (dim[0] * dim[1] * dim[2] <= Math.max(64, 4 * n)) break;
    size *= 1.25;
  }
  return { min, size, dim, cells: dim[0] * dim[1] * dim[2], maxRadius };
}

/** The field's kernels per context, kept between fields (`KeptKernels`) */
const fieldKernels = new WeakMap<ComputeContext, KeptKernels>();

function getFieldKernels(compute: ComputeContext) {
  let kernels = fieldKernels.get(compute);
  if (!kernels) fieldKernels.set(compute, (kernels = new KeptKernels()));
  return kernels;
}

function dispatchThreads(kernel: ComputeKernel, threads: number) {
  if (threads <= 0) return;
  const { x, y } = getDispatchSize(Math.ceil(threads / 64), MaxWorkgroups);
  kernel.dispatch(x, y);
}

/**
 * Slack of a batch's segment of `bricks` over its last need: about a layer of bricks around them (`bricks^(2/3)`), what
 * a unit moved a little gains or loses (its boundary's bricks); a tenth more alone fell short for small units (a
 * 50-atom chain at resolution 1: 30 bricks, 36 a frame later), a segment's slots its own (`writeSegmentSlots`)
 */
export function getSegmentBrickSlack(bricks: number) {
  return Math.ceil(Math.cbrt(bricks) ** 2);
}

/** Slots a small segment has at least, where it can mark as many: a single atom's sphere may touch 8 bricks */
const LeastSegmentBricks = 32;

/**
 * The slots of a batch's bricks by segment (`ranges` in order, each its bricks of the grid; its slots `capacities`,
 * those beyond `capacity` in all cut): each segment's kept bricks (`ses-brick-kept`), their starts (`prefixSum`), each
 * segment's first slot and its kept bricks (`ses-brick-bases`, also the kept count and the dispatch `args`), then each
 * marked brick's slot in its segment's (`ses-brick-segment-slots`); in the open compute pass, after the bricks' starts.
 * Returns the segments' values of `ses-brick-segments`
 */
export function writeSegmentSlots(
  compute: ComputeContext,
  kernel: (code: KernelCode, schema: KernelSchema, values: { [k: string]: ValueCell<any> }) => ComputeKernel,
  prefixSum: PrefixSum,
  label: string,
  slots: {
    ranges: readonly { readonly brickStart: number; readonly brickEnd: number }[];
    capacities: readonly number[];
    capacity: number;
    brickCount: number;
    metaSegments: number;
    flags: StorageBuffer;
    starts: StorageBuffer;
    meta: StorageBuffer;
    args: StorageBuffer;
  },
) {
  const { ranges, capacities } = slots;
  const count = ranges.length;
  const words = new Uint32Array(3 * count);
  // the segments' slots within the reserved: those beyond them cut (their units short, extracted again alone)
  let left = slots.capacity;
  for (let s = 0; s < count; ++s) {
    const own = Math.min(left, Math.max(0, Math.ceil(capacities[s])));
    left -= own;
    words[3 * s] = ranges[s].brickStart;
    words[3 * s + 1] = ranges[s].brickEnd;
    words[3 * s + 2] = own;
  }
  const segmentBricks = getScratchBuffer(compute, `${label} segment bricks`, Math.max(4, words.byteLength));
  if (words.byteLength > 0) segmentBricks.write(words);
  const kept = getScratchBuffer(compute, `${label} segment kept`, (count + 1) * 4);
  const keptStarts = getScratchBuffer(compute, `${label} segment starts`, (count + 1) * 4);
  const values = {
    uSegments: ValueCell.create(count),
    uMetaSegments: ValueCell.create(slots.metaSegments),
    segmentBricks: ValueCell.create(segmentBricks),
  };
  const brickStarts = ValueCell.create(slots.starts);
  dispatchThreads(
    kernel(SesBrickKeptKernel, SesBrickKeptSchema, { ...values, brickStarts, segmentKept: ValueCell.create(kept) }),
    count + 1,
  );
  prefixSum.run(kept, keptStarts, count + 1);
  const common = {
    ...values,
    uCount: ValueCell.create(slots.brickCount),
    brickStarts,
    brickMeta: ValueCell.create(slots.meta),
  };
  dispatchThreads(
    kernel(SesBrickBasesKernel, SesBrickBasesSchema, {
      ...common,
      segmentStarts: ValueCell.create(keptStarts),
      brickArgs: ValueCell.create(slots.args),
    }),
    count,
  );
  dispatchThreads(
    kernel(SesBrickSegmentSlotsKernel, SesBrickSegmentSlotsSchema, {
      ...common,
      brickFlags: ValueCell.create(slots.flags),
    }),
    slots.brickCount,
  );
  return values;
}

/**
 * A unit of a batch's field (`computeMolecularSurfaceField` `segments`): its atoms (`first`, `count` of the field's),
 * the key of its needs (`key`), its bricks of the grid (`brickStart` to `brickEnd`: by index, x fastest, a range of
 * the grid's: its own z slab)
 */
export interface MolecularSurfaceSegment {
  first: number;
  count: number;
  key?: object;
  brickStart: number;
  brickEnd: number;
  /** the most bricks it can mark, reserved up to `LeastSegmentBricks` */
  mostBricks?: number;
}

/**
 * A check nobody may wait for (a batch reads its segments' own, a failed extraction none) does not fail unhandled where
 * its read does (the context destroyed before it was read back); who waits for it still gets the error
 */
function ignoreUnread(check: Promise<unknown>) {
  check.catch(() => {});
}

/** Bytes of a segment's record (`ses-brick-segments`): read back by its extraction, its check */
export const MolecularSurfaceSegmentRecordBytes = 48;

/** What a segment of a field reserves (without the field's 64 more), or why the GPU can't compute it */
type SegmentPlan = {
  neighbours: number;
  arcs: number;
  points: number;
  bricks: number;
  /** its atoms' mean SAS radius */
  meanRadius: number;
  reason?: string;
};

/** The mean SAS radius of the `count` atoms from `first` on, those of the `index`-th unit of packed ones */
function getMeanRadius(
  atoms: MolecularSurfaceAtoms | PackedMolecularSurfaceAtoms,
  first: number,
  count: number,
  index: number,
) {
  if ('units' in atoms) return atoms.units[index].meanRadius;
  let sum = 0;
  for (let i = first, il = first + count; i < il; ++i) sum += atoms.radii[i];
  return sum / Math.max(1, count);
}

/**
 * The capacities of a segment: from what the last field of its key needed per atom (with `Headroom`, rescaled where
 * the radii or the resolution changed), else estimates
 */
function planSegment(
  atoms: MolecularSurfaceAtoms | PackedMolecularSurfaceAtoms,
  segment: MolecularSurfaceSegment,
  resolution: number,
  /** the segment's place in the field's: its unit of packed atoms */
  index = 0,
  stacked = false,
): SegmentPlan {
  const { first, count: n, key } = segment;
  const meanRadius = getMeanRadius(atoms, first, n, index);
  const last = key && lastNeeds.get(key);
  // neighbours (an atom's, a circle's) grow with the cube of the SAS radius (proteins, probe 1.4 Å: about 3.1 Å, at most
  // 66 neighbours an atom and 44 a circle; 3 Å: 205 and 121; 4 Å: 334 and 207), arcs and points an atom fall with its
  // square (7qpd: 2.4, 0.95, 0.7 arcs an atom), the band's bricks grow with the inverse square of the resolution: the
  // last needs of `key` rescaled where the probe (the radii) or the resolution changed, else each such change ran
  // every unit's field twice
  const volumeScale = (meanRadius / 3.1) ** 3;
  const radiusScale = last ? meanRadius / last.meanRadius : 1;
  const resolutionScale = last ? (last.resolution / resolution) ** 2 : 1;
  // the scalings are near (within a tenth on 1aon from 1.4 to 5 Å), so more headroom where they were applied
  const rescaled = Math.abs(radiusScale - 1) > 1e-6 || Math.abs(resolutionScale - 1) > 1e-6;
  const headroom = rescaled ? RescaledHeadroom : Headroom;
  // rescaled, never below a first field's estimate: a small unit's neighbours stop growing with the cube at large
  // probes (most atoms are neighbours), so scaling them down undershot (1aon's 725-atom units from 6 to 3 Å)
  const estimate = (perAtom: number, fallback: number) =>
    Math.ceil(n * (last ? (rescaled ? Math.max(perAtom * headroom, fallback) : perAtom * headroom) : fallback));
  const firstBricks = BricksPerAtomResolutionSq / resolution ** 2;
  // a larger probe a few more (7qpd: 7418, 8939, 10809 marked at 1.4, 3, 5 Å): by the radius, more than they grow
  const lastPerAtom = stacked ? (last?.stackedBricks ?? last?.bricks) : last?.bricks;
  const lastBricks =
    lastPerAtom !== undefined ? lastPerAtom * resolutionScale * Math.max(1, radiusScale) * headroom : undefined;
  const bricksPerAtom =
    lastBricks === undefined ? firstBricks : rescaled ? Math.max(lastBricks, firstBricks) : lastBricks;
  // what the GPU can't compute: where the last field of `key` found it, until the probe or the resolution changes
  const reason =
    last?.overflowed && !rescaled
      ? 'a circle has more exposed arcs than the circle kernel holds'
      : last?.bandTooLarge && !rescaled
        ? "the band's bricks exceed a storage buffer"
        : undefined;
  // of a batch each segment its own slots (`writeSegmentSlots`): slack for what a unit moved a little gains
  let bricks = Math.ceil(n * bricksPerAtom);
  if (stacked) {
    bricks = Math.max(
      bricks + getSegmentBrickSlack(n * bricksPerAtom),
      Math.min(segment.mostBricks ?? 0, LeastSegmentBricks),
    );
    // no more than its own: the slots are at most the grid's bricks, the last segments' cut by what others had over
    bricks = Math.min(bricks, segment.brickEnd - segment.brickStart);
  }
  return {
    neighbours: estimate((last?.neighbours ?? 0) * radiusScale ** 3, 64 * volumeScale),
    arcs: estimate((last?.arcs ?? 0) / radiusScale ** 2, 4),
    points: estimate((last?.points ?? 0) / radiusScale ** 2, 4),
    bricks,
    meanRadius,
    reason,
  };
}

/**
 * Why the GPU can't compute the field of `atoms` of `key` at `resolution`, by what its last field found (a circle of
 * more gaps than the circle kernel holds, a band beyond a storage buffer); undefined where it can: a batch's units of
 * such a key computed alone (`computeMolecularSurfaceField` `segments` fails with any)
 */
export function getMolecularSurfaceFieldUnfitReason(
  atoms: MolecularSurfaceAtoms | PackedMolecularSurfaceAtoms,
  key: object | undefined,
  resolution: number,
) {
  return planSegment(atoms, { first: 0, count: atoms.count, key, brickStart: 0, brickEnd: 0 }, resolution).reason;
}

/**
 * The exact molecular surface field of `atoms` on `grid` (probe radius `probeRadius`); with `texture`, written into it
 * (rgba fp16 3d, defined to the grid size, or with `growTexture` only grown) as the field `d − r_p` in alpha and the
 * group packed in rgb; with `bricks`, into the band's bricks (`MolecularSurfaceBricks`). Its commands are recorded
 * synchronously, nothing read back before: the capacities come from the last field of `key`, else estimates, and the
 * check (`MolecularSurfaceFieldCheck`, afterwards) tells a field short of one, to be computed again with the next
 * field of the same `key` (without one nothing is kept: estimates again). Fails (`ok: false`, nothing recorded: the
 * CPU computes those) where the dense grid, the neighbour lists, the arcs or the points would exceed a storage buffer,
 * or the last field of `key` found a circle of more gaps than the circle kernel holds or a band beyond a storage
 * buffer (until the probe or the resolution changes)
 */
export function computeMolecularSurfaceField(
  compute: ComputeContext,
  atoms: MolecularSurfaceAtoms | PackedMolecularSurfaceAtoms,
  grid: MolecularSurfaceGrid,
  probeRadius: number,
  texture?: Texture,
  options?: {
    growTexture?: boolean;
    /**
     * what the field is of: an object of its own (e.g. a visual's, kept across its updates and a trajectory's frames),
     * its last needs size the first try; none, estimates
     */
    key?: object;
    /** also the bricks of the band the marching cubes read (`MolecularSurfaceBricks`) */
    bricks?: boolean;
    /** brick slots to reserve (else from the needs of `key`, or an estimate) */
    brickSlots?: number;
    /** the check read by the caller (`checkRead`), else by the field */
    deferCheckRead?: boolean;
    /**
     * the units of a batch (with `bricks`): each its atoms and its bricks of the grid (`MolecularSurfaceSegment`), its
     * capacities from its own needs (`key` none), its check its own (`segments` of the result)
     */
    segments?: readonly MolecularSurfaceSegment[];
  },
): MolecularSurfaceFieldResult {
  const { dim, resolution } = grid;
  const [dx, dy, dz] = dim;
  const cells = dx * dy * dz;
  const bricked = !!options?.bricks;
  if (!bricked && cells * 4 > compute.maxStorageBufferSize) {
    return { ok: false, reason: 'the grid exceeds a storage buffer' };
  }

  const n = atoms.count;
  const coarse = getCellGrid(atoms);
  const maxRadius = coarse.maxRadius;

  // the commands of an earlier field submitted: the buffers below are kept between fields, and a write goes ahead of
  // commands not yet submitted (`StorageBuffer.write`)
  compute.submit();
  // kept per context between fields, grown where short (`getScratchBuffer`): a field of the same sizes (a trajectory's
  // frames, a structure's many units) binds the same buffers, its kernels' bind groups reused (`KeptKernels`); what
  // a kernel reads before writing is cleared below
  const buffer = (byteLength: number, label: string) => getScratchBuffer(compute, label, Math.max(4, byteLength));
  const atomBuffer = buffer(n * 16, 'molecular surface atoms');
  const groupBuffer = buffer(n * 4, 'molecular surface groups');
  const packed = 'units' in atoms && n > 0 ? writePackedAtoms(compute, atoms.units, atoms.store, buffer) : undefined;
  if (!('units' in atoms) && n > 0) {
    const atomData = new Float32Array(n * 4);
    for (let i = 0; i < n; ++i) {
      atomData[4 * i] = atoms.positions[3 * i];
      atomData[4 * i + 1] = atoms.positions[3 * i + 1];
      atomData[4 * i + 2] = atoms.positions[3 * i + 2];
      atomData[4 * i + 3] = atoms.radii[i];
    }
    atomBuffer.write(atomData);
    groupBuffer.write(atoms.groups);
  }

  // the neighbour search: the atoms counted and sorted by coarse cell, then each atom's neighbours counted, offset
  // (a prefix sum) and written
  const cellCounts = buffer(coarse.cells * 4, 'molecular surface cell counts');
  const cellStarts = buffer(coarse.cells * 4, 'molecular surface cell starts');
  const atomCell = buffer(n * 4, 'molecular surface atom cells');
  const atomRank = buffer(n * 4, 'molecular surface atom ranks');
  const sorted = buffer(n * 4, 'molecular surface sorted atoms');
  const nbCount = buffer((n + 1) * 4, 'molecular surface neighbour counts');
  const nbOffsets = buffer((n + 1) * 4, 'molecular surface neighbour offsets');
  const prefixSum = getPrefixSum(compute);

  // kept between calls (see `getScratchBuffer`), cleared per field: a value per cell of the grid, or with `bricks` of
  // the kept bricks (known after the circles)
  let sas!: StorageBuffer;
  let dist!: StorageBuffer;
  let owner!: StorageBuffer;
  const storeCells = (count: number) => {
    sas = getScratchBuffer(compute, 'molecular surface sas', count * 4);
    // with bricks the groups follow the values (`ses-brick-write`)
    dist = getScratchBuffer(compute, 'molecular surface dist', count * (bricked ? 8 : 4));
    owner = getScratchBuffer(compute, 'molecular surface owner', count * 4);
    if (count > 0) {
      sas.clear(0, count * 4);
      dist.clear(0, count * 4);
      owner.clear(0, count * 4);
    }
  };
  // the cells' storage for the kernels that write them (`BrickBindings`): dense until the bricks are known
  let brickBindings = {
    dBricks: ValueCell.create(false),
    uBrickDim: ValueCell.create(Vec3.create(1, 1, 1)),
    brickMeta: ValueCell.create(buffer(4, 'molecular surface no bricks')),
  };
  const counters = buffer(20, 'molecular surface counters');
  const atomFlags = buffer(n * 4, 'molecular surface atom flags');

  // the field is exact within the iso level and two cells of an arc or a point, the SAS distance within two cells
  // outside: all the marching cubes read, the values at the corners of the edges the surface crosses and the central
  // differences of their normals (`calcMolecularSurface`'s `tube`)
  const tube = probeRadius + resolution * 2.001;
  const band = resolution * 2.001;
  const footprint = (extent: number) => Math.ceil((2 * extent) / resolution) + 2;

  const grid3 = {
    uGridDim: ValueCell.create(Vec3.clone(dim)),
    uGridMin: ValueCell.create(Vec3.clone(grid.min)),
    uResolution: ValueCell.create(resolution),
  };
  const cell3 = {
    uCellMin: ValueCell.create(coarse.min),
    uCellSize: ValueCell.create(coarse.size),
    uCellDim: ValueCell.create(coarse.dim),
    uCount: ValueCell.create(n),
  };
  const fieldKernels = getFieldKernels(compute);
  const kernel = (code: KernelCode, schema: KernelSchema, values: { [k: string]: ValueCell<any> }, slot = '') =>
    fieldKernels.get(compute, `${code.name}${slot}`, code, schema, values);

  const bin = kernel(SesBinKernel, SesBinSchema, {
    ...cell3,
    atoms: ValueCell.create(atomBuffer),
    cellCounts: ValueCell.create(cellCounts),
    atomCell: ValueCell.create(atomCell),
    atomRank: ValueCell.create(atomRank),
  });
  const scatter = kernel(SesScatterKernel, SesScatterSchema, {
    uCount: cell3.uCount,
    atomCell: ValueCell.create(atomCell),
    atomRank: ValueCell.create(atomRank),
    cellStarts: ValueCell.create(cellStarts),
    sorted: ValueCell.create(sorted),
  });
  const neighbourCount = kernel(SesNeighbourCountKernel, SesNeighbourCountSchema, {
    ...cell3,
    atoms: ValueCell.create(atomBuffer),
    cellStarts: ValueCell.create(cellStarts),
    cellCounts: ValueCell.create(cellCounts),
    sorted: ValueCell.create(sorted),
    nbCount: ValueCell.create(nbCount),
    counters: ValueCell.create(counters),
  });

  const atomsFootprint = footprint(maxRadius + band);
  const atomThreads = n * atomsFootprint * atomsFootprint;

  // the lists, the circles and the bricks: room for each segment's needs (a unit's, alone: the field's), from what the
  // last field of its key needed (a trajectory's frames: the same atoms), else estimates
  const parts = options?.segments ?? [{ first: 0, count: n, key: options?.key, brickStart: 0, brickEnd: 0 }];
  const segmented = !!options?.segments;
  const plans = parts.map((p, i) => planSegment(atoms, p, resolution, i, segmented));
  const failed = plans.find((p) => p.reason);
  if (failed) return { ok: false, reason: failed.reason! };
  const sum = (get: (p: SegmentPlan) => number) => plans.reduce((a, p) => a + get(p), 0) + 64;
  const capacity = sum((p) => p.neighbours);
  const arcCapacity = sum((p) => p.arcs);
  const pointCapacity = sum((p) => p.points);
  // what the GPU can't compute: the CPU computes those (the visual); buffers beyond a storage buffer before any command
  // uses them (a submission with them fails, and its check reads zeros: complete)
  const maxBytes = compute.maxStorageBufferSize;
  // a kept cell's `dist`: its value, then its group (`ses-brick-write`)
  const brickStorable = Math.floor(maxBytes / (8 * BrickSize ** 3));
  if (capacity * 4 > maxBytes || arcCapacity * 32 > maxBytes || pointCapacity * 32 > maxBytes) {
    return { ok: false, reason: 'the neighbour lists, arcs or points exceed a storage buffer' };
  }
  // the lists and the circles, their capacities from what the last field of `key` needed (a trajectory's frames: the
  // same atoms), else estimates; not read back before the field goes on: a field short of them is found afterwards
  // (`MolecularSurfaceFieldCheck`) and computed again
  const nbIndices = buffer(capacity * 4, 'molecular surface neighbours');
  const nbAtom = buffer(capacity * 4, 'molecular surface neighbour atoms');
  const arcs = buffer(arcCapacity * 32, 'molecular surface arcs');
  const points = buffer(pointCapacity * 32, 'molecular surface points');
  const neighbourFill = kernel(SesNeighbourFillKernel, SesNeighbourFillSchema, {
    ...cell3,
    uCapacity: ValueCell.create(capacity),
    atoms: ValueCell.create(atomBuffer),
    cellStarts: ValueCell.create(cellStarts),
    cellCounts: ValueCell.create(cellCounts),
    sorted: ValueCell.create(sorted),
    nbOffsets: ValueCell.create(nbOffsets),
    nbIndices: ValueCell.create(nbIndices),
    nbAtom: ValueCell.create(nbAtom),
  });
  const atomsKernel = (pass: number) =>
    kernel(
      SesAtomsKernel,
      SesAtomsSchema,
      {
        ...grid3,
        uFootprint: ValueCell.create(atomsFootprint),
        uCount: ValueCell.create(n),
        uBand: ValueCell.create(band),
        uTube: ValueCell.create(tube),
        uProbeRadius: ValueCell.create(probeRadius),
        uPass: ValueCell.create(pass),
        ...brickBindings,
        atoms: ValueCell.create(atomBuffer),
        nbOffsets: ValueCell.create(nbOffsets),
        nbIndices: ValueCell.create(nbIndices),
        sas: ValueCell.create(sas),
        dist: ValueCell.create(dist),
        owner: ValueCell.create(owner),
        atomFlags: ValueCell.create(atomFlags),
      },
      ` ${pass}`,
    );
  const circles = kernel(SesCirclesKernel, SesCirclesSchema, {
    uCount: ValueCell.create(n),
    uCapacity: ValueCell.create(capacity),
    uArcCapacity: ValueCell.create(arcCapacity),
    uPointCapacity: ValueCell.create(pointCapacity),
    atoms: ValueCell.create(atomBuffer),
    nbOffsets: ValueCell.create(nbOffsets),
    nbIndices: ValueCell.create(nbIndices),
    nbAtom: ValueCell.create(nbAtom),
    arcs: ValueCell.create(arcs),
    points: ValueCell.create(points),
    counters: ValueCell.create(counters),
    atomFlags: ValueCell.create(atomFlags),
  });

  if (!bricked) storeCells(cells);
  counters.clear(0, 20);
  cellCounts.clear(0, coarse.cells * 4);
  nbCount.clear(0, (n + 1) * 4);
  atomFlags.clear(0, n * 4);
  // three passes, timed apart (`GpuTimer`)
  if (n > 0) {
    compute.beginComputePass({ label: 'molecular surface neighbours' });
    if (packed) {
      const gather = kernel(GatherAtomsKernel, GatherAtomsSchema, {
        ...packed,
        dGroups: ValueCell.create(true),
        dQuads: ValueCell.create(false),
        uAtomCount: ValueCell.create(n),
        atoms: ValueCell.create(atomBuffer),
        groups: ValueCell.create(groupBuffer),
      });
      dispatchThreads(gather, n);
    }
    dispatchThreads(bin, n);
    prefixSum.run(cellCounts, cellStarts, coarse.cells);
    dispatchThreads(scatter, n);
    dispatchThreads(neighbourCount, n);
    // n + 1 counts, the last 0: the offsets end with the total
    prefixSum.run(nbCount, nbOffsets, n + 1);
    dispatchThreads(neighbourFill, n);
    compute.endComputePass();
    if (!bricked) {
      compute.beginComputePass({ label: 'molecular surface atoms' });
      dispatchThreads(atomsKernel(0), atomThreads);
      compute.endComputePass();
    }
    compute.beginComputePass({ label: 'molecular surface circles' });
    dispatchThreads(circles, capacity);
    compute.endComputePass();
  }

  const arcsFootprint = footprint(maxRadius + tube);
  const pointsFootprint = footprint(tube);
  // the marks' footprints in test boxes (`markBricks`)
  const window = [probeRadius - band, tube] as const;
  const boxFootprint = (extent: number) => Math.floor((2 * extent) / (BoxSize * resolution)) + 2;
  const markArcsFootprint = boxFootprint(maxRadius + window[1]);
  const markPointsFootprint = boxFootprint(window[1]);
  // the arcs' and points' kernels dispatched from the circles' counts on the GPU (`ses-candidate-args`)
  const candidateArgs = getScratchBuffer(compute, 'molecular surface candidate dispatch', 48);
  const candidateArgsKernel = kernel(SesCandidateArgsKernel, SesCandidateArgsSchema, {
    uArcCapacity: ValueCell.create(arcCapacity),
    uPointCapacity: ValueCell.create(pointCapacity),
    uColumns: ValueCell.create(
      Vec4.create(arcsFootprint ** 2, pointsFootprint ** 2, markArcsFootprint ** 2, markPointsFootprint ** 2),
    ),
    counts: ValueCell.create(counters),
    candidateArgs: ValueCell.create(candidateArgs),
  });
  compute.beginComputePass({ label: 'molecular surface candidates' });
  candidateArgsKernel.dispatch(1);
  compute.endComputePass();
  const candidateCount = (isArcs: boolean) => ({
    uCount: ValueCell.create(isArcs ? arcCapacity : pointCapacity),
    uCountSlot: ValueCell.create(isArcs ? 0 : 1),
    counts: ValueCell.create(counters),
  });
  const primitiveKernel = (code: KernelCode, pass: number, isArcs: boolean) =>
    kernel(
      code,
      isArcs ? SesArcsSchema : SesPointsSchema,
      {
        ...grid3,
        uFootprint: ValueCell.create(isArcs ? arcsFootprint : pointsFootprint),
        ...candidateCount(isArcs),
        uTube: ValueCell.create(tube),
        uProbeRadius: ValueCell.create(probeRadius),
        uPass: ValueCell.create(pass),
        ...brickBindings,
        atoms: ValueCell.create(atomBuffer),
        sas: ValueCell.create(sas),
        dist: ValueCell.create(dist),
        owner: ValueCell.create(owner),
        ...(isArcs ? { arcs: ValueCell.create(arcs) } : { points: ValueCell.create(points) }),
      },
      ` ${pass}`,
    );
  const runPrimitives = (pass: number) => {
    primitiveKernel(SesArcsKernel, pass, true).dispatchIndirect(candidateArgs, 0);
    primitiveKernel(SesPointsKernel, pass, false).dispatchIndirect(candidateArgs, 12);
  };

  // the bricks after the circles (their candidates), then the cells of the kept ones and the atom pass into them; their
  // slots reserved from the last field's needs (a first field: an estimate), not read back: a field short of them is
  // found afterwards (`MolecularSurfaceBricks.complete`) and computed again
  let bricks: ReturnType<typeof markBricks> | undefined;
  if (bricked) {
    const brickTotal = Math.ceil(dx / BrickSize) * Math.ceil(dy / BrickSize) * Math.ceil(dz / BrickSize);
    const slots = Math.max(1, Math.min(brickTotal, brickStorable, options?.brickSlots ?? sum((p) => p.bricks)));
    const marked = markBricks(slots);
    bricks = marked;
    storeCells(slots * BrickSize ** 3);
    brickBindings = {
      dBricks: ValueCell.create(true),
      uBrickDim: ValueCell.create(marked.dim),
      brickMeta: ValueCell.create(marked.meta),
    };
    compute.beginComputePass({ label: 'molecular surface atoms' });
    dispatchThreads(atomsKernel(0), atomThreads);
    compute.endComputePass();
  }

  compute.beginComputePass({ label: 'molecular surface field' });
  runPrimitives(0);
  // the owners: of the SAS distance first, then of the field (its writers in the same order as the values)
  // the owners of the SAS distance matter only outside the SAS within a cell of the level (`ownerMatters` in the
  // kernels): where a cell reaches the probe radius
  if (resolution * 1.01 >= probeRadius) dispatchThreads(atomsKernel(1), atomThreads);
  dispatchThreads(atomsKernel(2), atomThreads);
  runPrimitives(2);
  compute.endComputePass();

  if (bricks) {
    const write = kernel(SesBrickWriteKernel, SesBrickWriteSchema, {
      brickMeta: ValueCell.create(bricks.meta),
      uCells: ValueCell.create(bricks.capacity * BrickSize ** 3),
      uProbeRadius: ValueCell.create(probeRadius),
      uClamp: ValueCell.create(probeRadius + 4 * resolution),
      sas: ValueCell.create(sas),
      dist: ValueCell.create(dist),
      owner: ValueCell.create(owner),
      groups: ValueCell.create(groupBuffer),
    });
    compute.beginComputePass({ label: 'molecular surface write' });
    write.dispatchIndirect(bricks.args, 0);
    compute.endComputePass();
  } else if (texture) {
    if (options?.growTexture) {
      const [w, h, d] = [texture.getWidth(), texture.getHeight(), texture.getDepth()];
      if (w < dx || h < dy || d < dz) texture.define(Math.max(w, dx), Math.max(h, dy), Math.max(d, dz));
    } else {
      texture.define(dx, dy, dz);
    }
    const write = kernel(SesWriteKernel, SesWriteSchema, {
      uGridDim: grid3.uGridDim,
      uProbeRadius: ValueCell.create(probeRadius),
      uClamp: ValueCell.create(probeRadius + 4 * resolution),
      sas: ValueCell.create(sas),
      dist: ValueCell.create(dist),
      owner: ValueCell.create(owner),
      groups: ValueCell.create(groupBuffer),
      outField: ValueCell.create(texture),
    });
    compute.beginComputePass({ label: 'molecular surface write' });
    write.dispatch(Math.ceil(dx / 4), Math.ceil(dy / 4), Math.ceil(dz / 4));
    compute.endComputePass();
  }

  // what the field needed, read back afterwards in one read: the next field's needs, and whether this one had room;
  // of a batch per segment (its record, `ses-brick-segments`: read by its extraction)
  const brickCapacity = bricks?.capacity ?? 0;
  /**
   * the check of `words` (the counters, the neighbour total, the kept and the marked bricks), of a segment `s` (its
   * atoms, its marked and kept bricks) or of the field; its key's needs recorded
   */
  const toCheck = (
    words: Uint32Array,
    s: number | undefined,
    own?: { readonly kept: number; readonly marked: number },
  ): MolecularSurfaceFieldCheck => {
    const [arcsFound, pointsFound, overflow, mostNeighbours, mostHits, neighbourTotal, , markedAll] = words;
    const marked = own ? own.marked : markedAll;
    const part = parts[s ?? 0];
    const atomCount = part.count;
    if (atomCount > 0 && n > 0) {
      // a short capacity cut off what came after it: the circles of lists cut short found fewer arcs and points, and
      // marks of arcs or points cut short fewer bricks; their needs scaled by how short it was (else each run found
      // the next capacity short, more runs than a surface is extracted). A batch's lists, arcs and points by its
      // atoms (a segment's own not counted apart), its bricks by the segment
      const listsShort = Math.max(1, neighbourTotal / capacity);
      const arcs = arcsFound * listsShort;
      const points = pointsFound * listsShort;
      const candidatesShort = Math.max(listsShort, arcs / arcCapacity, points / pointCapacity);
      const { key } = part;
      const before = key && lastNeeds.get(key);
      const perAtom = bricks ? (marked * candidatesShort) / atomCount : before?.bricks;
      if (key)
        lastNeeds.set(key, {
          neighbours: neighbourTotal / n,
          arcs: arcs / n,
          points: points / n,
          maxNeighbours: mostNeighbours,
          maxHits: mostHits,
          bricks: segmented ? (before?.bricks ?? perAtom) : perAtom,
          stackedBricks: segmented ? perAtom : before?.stackedBricks,
          // a batch's overflow not of a segment known: each made again alone, which tells
          overflowed: !!overflow && !segmented,
          bandTooLarge: !!bricks && marked > brickStorable,
          meanRadius: plans[s ?? 0].meanRadius,
          resolution,
        });
    }
    const complete =
      !overflow &&
      neighbourTotal <= capacity &&
      arcsFound <= arcCapacity &&
      pointsFound <= pointCapacity &&
      (!bricks || (own ? own.marked <= own.kept : markedAll <= brickCapacity));
    return {
      complete,
      arcCount: arcsFound,
      pointCount: pointsFound,
      maxNeighbours: mostNeighbours,
      maxHits: mostHits,
      markedBricks: bricks ? marked : 0,
    };
  };
  const brickResult = bricks && {
    brickDim: bricks.dim,
    capacity: brickCapacity,
    meta: bricks.meta,
    data: dist,
    args: bricks.args,
  };
  if (segmented && bricks) {
    const { table, args, metaSegments } = bricks.segments!;
    const reads = parts.map(() => {
      let provide!: (read: Promise<ArrayBuffer>) => void;
      const read = new Promise<ArrayBuffer>((resolve) => {
        provide = resolve;
      });
      return { read, provide };
    });
    const checks = reads.map(({ read }, s) =>
      read.then((data) => {
        const words = new Uint32Array(data);
        return toCheck(words.subarray(4, 12), s, { kept: words[1], marked: words[2] });
      }),
    );
    const check = Promise.all(checks).then((all) => ({ ...all[0], complete: all.every((c) => c.complete) }));
    for (const c of [...checks, check]) ignoreUnread(c);
    return {
      ok: true,
      check,
      buffers: { sas, dist, owner },
      bricks: brickResult,
      segments: { table, args, metaSegments, checks, provide: (s, read) => reads[s].provide(read) },
    };
  }
  const checkBuffer = getScratchBuffer(compute, 'molecular surface check', 32);
  counters.copyTo(checkBuffer, 0, 0, 20);
  nbOffsets.copyTo(checkBuffer, n * 4, 20, 4);
  if (bricks) bricks.meta.copyTo(checkBuffer, 0, 24, 8);
  let provide: ((read: Promise<ArrayBuffer>) => void) | undefined;
  const read = options?.deferCheckRead
    ? new Promise<ArrayBuffer>((resolve) => {
        provide = resolve;
      })
    : checkBuffer.readAsync(0, 32);
  const check = read.then((data) => toCheck(new Uint32Array(data), undefined));
  ignoreUnread(check);
  return {
    ok: true,
    check,
    checkRead: provide && { buffer: checkBuffer, byteLength: 32, provide },
    buffers: { sas, dist, owner },
    bricks: brickResult,
  };

  /**
   * The bricks of the band: each candidate (a face, an exposed arc or point) marks the bricks whose test boxes may
   * hold a value of the window, where it can be nearest (`ses-mark-*`), then slots by a prefix sum (`ses-brick-slots`)
   */
  function markBricks(capacity: number) {
    const boxDim = Vec3.create(Math.ceil(dx / BoxSize), Math.ceil(dy / BoxSize), Math.ceil(dz / BoxSize));
    const brickDim = Vec3.create(Math.ceil(dx / BrickSize), Math.ceil(dy / BrickSize), Math.ceil(dz / BrickSize));
    const count = brickDim[0] * brickDim[1] * brickDim[2];
    // a last 0: the starts end with the total
    const flags = buffer((count + 1) * 4, 'molecular surface brick flags');
    const starts = buffer((count + 1) * 4, 'molecular surface brick starts');
    // the counts, the table, the active list (`MolecularSurfaceBricks.meta`)
    // then of a batch per segment its first kept slot and its kept bricks (`recordSegments`)
    const meta = getScratchBuffer(
      compute,
      'molecular surface brick meta',
      (2 + count + capacity + (segmented ? 2 * parts.length : 0)) * 4,
    );
    const mark = (code: KernelCode, schema: KernelSchema, fp: number, input: object, indirect?: number) => {
      const k = kernel(code, schema, {
        uGridMin: grid3.uGridMin,
        uResolution: grid3.uResolution,
        uBoxDim: ValueCell.create(boxDim),
        uBrickDim: ValueCell.create(brickDim),
        uFootprint: ValueCell.create(fp),
        uCount: ValueCell.create(n),
        uWindow: ValueCell.create(window),
        uBoxRadius: ValueCell.create(((BoxSize - 1) / 2) * resolution * Math.sqrt(3)),
        atoms: ValueCell.create(atomBuffer),
        brickFlags: ValueCell.create(flags),
        ...input,
      });
      if (indirect !== undefined) k.dispatchIndirect(candidateArgs, indirect);
      else dispatchThreads(k, n * fp * fp);
    };
    flags.clear(0, (count + 1) * 4);
    compute.beginComputePass({ label: 'molecular surface bricks' });
    if (n > 0) {
      mark(SesMarkAtomsKernel, SesMarkAtomsSchema, boxFootprint(maxRadius - window[0]), {
        atomFlags: ValueCell.create(atomFlags),
      });
      const arcsInput = { ...candidateCount(true), arcs: ValueCell.create(arcs) };
      mark(SesMarkArcsKernel, SesMarkArcsSchema, markArcsFootprint, arcsInput, 24);
      const pointsInput = { ...candidateCount(false), points: ValueCell.create(points) };
      mark(SesMarkPointsKernel, SesMarkPointsSchema, markPointsFootprint, pointsInput, 36);
    }
    prefixSum.run(flags, starts, count + 1);
    const args = getScratchBuffer(compute, 'molecular surface brick dispatch', 12);
    let segments: ReturnType<typeof recordSegments> | undefined;
    if (segmented) {
      // each segment its own slots (its needs'): one short of them takes none of the others'
      segments = recordSegments(capacity, count, flags, starts, meta, args, 2 + count + capacity);
    } else {
      const slots = kernel(SesBrickSlotsKernel, SesBrickSlotsSchema, {
        uCount: ValueCell.create(count),
        uCapacity: ValueCell.create(capacity),
        brickFlags: ValueCell.create(flags),
        brickStarts: ValueCell.create(starts),
        brickMeta: ValueCell.create(meta),
      });
      dispatchThreads(slots, count);
      const argsKernel = kernel(SesBrickArgsKernel, SesBrickArgsSchema, {
        uCount: ValueCell.create(count),
        uCapacity: ValueCell.create(capacity),
        brickStarts: ValueCell.create(starts),
        brickMeta: ValueCell.create(meta),
        brickArgs: ValueCell.create(args),
      });
      argsKernel.dispatch(1);
    }
    compute.endComputePass();
    return { dim: brickDim, capacity, meta, args, segments };
  }

  /**
   * The slots of a batch's bricks by segment, each segment's its plan's (`writeSegmentSlots`), then each segment's
   * record (its kept slots, its marked bricks, the field's check) and its extraction's dispatch (`ses-brick-segments`):
   * after the bricks, in their pass (the counters final before it)
   */
  function recordSegments(
    capacity: number,
    brickCount: number,
    flags: StorageBuffer,
    starts: StorageBuffer,
    meta: StorageBuffer,
    brickArgs: StorageBuffer,
    metaSegments: number,
  ) {
    const segmentValues = writeSegmentSlots(compute, kernel, prefixSum, 'molecular surface', {
      ranges: parts,
      capacities: plans.map((p) => p.bricks),
      capacity,
      brickCount,
      metaSegments,
      flags,
      starts,
      meta,
      args: brickArgs,
    });
    const count = parts.length;
    const table = getScratchBuffer(compute, 'molecular surface segments', count * MolecularSurfaceSegmentRecordBytes);
    const args = getScratchBuffer(compute, 'molecular surface segment dispatch', count * 12);
    const segmentsKernel = kernel(SesBrickSegmentsKernel, SesBrickSegmentsSchema, {
      ...segmentValues,
      uAtoms: ValueCell.create(n),
      brickStarts: ValueCell.create(starts),
      brickMeta: ValueCell.create(meta),
      counters: ValueCell.create(counters),
      nbOffsets: ValueCell.create(nbOffsets),
      segments: ValueCell.create(table),
      segmentArgs: ValueCell.create(args),
    });
    dispatchThreads(segmentsKernel, count);
    return { table, args, metaSegments };
  }
}
