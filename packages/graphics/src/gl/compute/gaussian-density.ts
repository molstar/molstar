/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { Box3D } from '@molstar/core/math/geometry';
import { Vec2, Vec3 } from '@molstar/core/math/linear-algebra';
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
import type { GraphicsContext } from '../context.js';
import { DefineSpec, UniformSpec } from '../renderable/schema.js';
import type { Texture } from '../texture.js';
import { KeptKernels } from './kept-kernels.js';
import {
  MolecularSurfaceSegmentRecordBytes,
  SesBrickBasesKernel,
  SesBrickBasesSchema,
  SesBrickKeptKernel,
  SesBrickKeptSchema,
  SesBrickSegmentSlotsKernel,
  SesBrickSegmentSlotsSchema,
  SesBrickSegmentsKernel,
  SesBrickSegmentsSchema,
  writeSegmentSlots,
} from './molecular-surface.js';
import { createPrefixSum, getDispatchSize, type PrefixSum, PrefixSumKernels } from './prefix-sum.js';
import type { PackedAtomStore } from './packed-atoms.js';
import {
  GatherAtomQuadsSchema,
  GatherAtomsKernel,
  type PackedAtomsUnit,
  writePackedAtoms,
} from './packed-atoms-gather.js';
import { getScratchBuffer } from './scratch.js';
// the kernels' WGSL, registered there: bundled only with the GPU Gaussian density
import '../extend/gaussian-density.wgsl-programs.js';

/**
 * The Gaussian density of atoms into a 3d texture with compute kernels, as the splatting into its slices on WebGL: per
 * atom the cells of its quad in each slice near the atom, the density summed (fixed-point atomics) and the nearness of
 * the nearest atom (`gd-accumulate`), then the group of the nearest atom (`gd-group`), written as rgb (packed group)
 * and alpha (density) into the texture (`gd-write`). Grids whose cells exceed the storage buffer limit are processed in
 * slabs of slices. Or into bricks (`computeGaussianDensityBricks`): a batch of units stacked along z, the bricks their
 * atoms' footprints touch (`gd-mark`; packed atoms decoded and stacked before, `atoms-gather`), the cells stored by
 * slot, the density and group written for the marching cubes (`gd-brick-write`).
 */

export const GdAccumulateKernel = KernelCode('gd-accumulate', [64]);
export const GdGroupKernel = KernelCode('gd-group', [64]);
export const GdWriteKernel = KernelCode('gd-write', [4, 4, 4]);
export const GdMarkKernel = KernelCode('gd-mark', [64]);
export const GdBrickWriteKernel = KernelCode('gd-brick-write', [64]);

const GridUniforms = {
  uGridDim: UniformSpec('iv3'),
  /** first slice and slice count of the slab */
  uSlab: UniformSpec('iv2'),
};

const AtomInput = {
  ...GridUniforms,
  uAtomCount: UniformSpec('i'),
  /** cells per side of the largest quad */
  uFootprint: UniformSpec('i'),
  uBboxMin: UniformSpec('v3'),
  uBboxSize: UniformSpec('v3'),
  uResolution: UniformSpec('f'),
  uRadiusFactorInv: UniformSpec('f'),
  /** slices above and below an atom with a contribution */
  uZRange: UniformSpec('f'),
  /** position and radius */
  atoms: StorageBufferSpec('vec4<f32>', 'read'),
};

export const GdAccumulateSchema = {
  ...AtomInput,
  uAlpha: UniformSpec('f'),
  density: StorageBufferSpec('atomic<u32>', 'read-write'),
  nearness: StorageBufferSpec('atomic<u32>', 'read-write'),
};

export const GdGroupSchema = {
  ...AtomInput,
  nearness: StorageBufferSpec('u32', 'read'),
  winner: StorageBufferSpec('atomic<u32>', 'read-write'),
};

export const GdWriteSchema = {
  ...GridUniforms,
  density: StorageBufferSpec('u32', 'read'),
  winner: StorageBufferSpec('u32', 'read'),
  groups: StorageBufferSpec('f32', 'read'),
  outDensity: StorageTextureSpec('rgba', 'fp16', '3d', 'write'),
};

/** The cells stored by brick (`dBricks`): per atom its quad's center (`quads`, grid cells), the bricks' slots */
const BrickInput = {
  dBricks: DefineSpec('boolean'),
  uBrickDim: UniformSpec('iv3'),
  /** the kept and marked bricks' counts, then per brick its slot plus one (0 not kept), then per slot its brick */
  brickMeta: StorageBufferSpec('u32', 'read'),
  quads: StorageBufferSpec('vec2<f32>', 'read'),
};

export const GdAccumulateBricksSchema = { ...GdAccumulateSchema, ...BrickInput };
export const GdGroupBricksSchema = { ...GdGroupSchema, ...BrickInput };

export const GdMarkSchema = {
  uGridDim: UniformSpec('iv3'),
  uAtomCount: UniformSpec('i'),
  uBboxMin: UniformSpec('v3'),
  uResolution: UniformSpec('f'),
  uZRange: UniformSpec('f'),
  uBrickDim: UniformSpec('iv3'),
  atoms: StorageBufferSpec('vec4<f32>', 'read'),
  quads: StorageBufferSpec('vec2<f32>', 'read'),
  brickFlags: StorageBufferSpec('u32', 'read-write'),
};

export const GdBrickWriteSchema = {
  /** the reserved slots' cells: the groups follow the values */
  uCells: UniformSpec('i'),
  brickMeta: StorageBufferSpec('u32', 'read'),
  winner: StorageBufferSpec('u32', 'read'),
  groups: StorageBufferSpec('f32', 'read'),
  /** the summed density (fixed point), then the values (f32) in place and the groups plus one after them */
  density: StorageBufferSpec('u32', 'read-write'),
};

/** Per-dimension dispatch limit of the WebGPU core */
const MaxWorkgroups = 65535;

/** Contributions to the density below this fraction of an atom's peak are left out */
const DensityCutoff = 1e-4;

/** Cells a side of a brick (`IsosurfaceBrickSize`) */
const BrickSize = 8;

/**
 * Columns per side of the quads of atoms of at most `maxRadius`, and the slices above and below an atom with a
 * contribution: the density down to the cutoff, the nearest atom and its group up to the radius factor (with the group
 * tolerance)
 */
export function getGaussianDensityReach(
  maxRadius: number,
  resolution: number,
  smoothness: number,
  radiusFactor: number,
) {
  const footprint = Math.ceil((maxRadius * 3) / resolution + resolution) + 1;
  const densityRange = maxRadius * Math.sqrt(-Math.log(DensityCutoff) / smoothness);
  const zRange = Math.max(densityRange, radiusFactor * (1 + resolution * 0.05)) / resolution;
  return { footprint, zRange };
}

export function isComputeGaussianDensitySupported(
  graphics: GraphicsContext,
): graphics is GraphicsContext & { compute: ComputeContext } {
  const { compute } = graphics;
  return (
    !!compute &&
    compute.isKernelSupported(GdAccumulateKernel) &&
    compute.isKernelSupported(GdGroupKernel) &&
    compute.isKernelSupported(GdWriteKernel)
  );
}

export interface GaussianDensityAtoms {
  count: number;
  /** xyz per atom */
  positions: Float32Array;
  radii: Float32Array;
  groups: Float32Array;
  maxRadius: number;
}

export interface GaussianDensityGrid {
  box: Box3D;
  dim: Vec3;
  resolution: number;
  /** `alpha` of the Gaussian */
  smoothness: number;
  radiusFactor: number;
}

/** The kernels of `computeGaussianDensity`, see `ComputeContext.prepareKernels` */
export const GaussianDensityKernels: readonly KernelRequest[] = [
  { code: GdAccumulateKernel, schema: GdAccumulateSchema },
  { code: GdGroupKernel, schema: GdGroupSchema },
  { code: GdWriteKernel, schema: GdWriteSchema },
];

/** The kernels of `computeGaussianDensityBricks`, see `ComputeContext.prepareKernels` */
export const GaussianDensityBrickKernels: readonly KernelRequest[] = [
  ...PrefixSumKernels,
  { code: GdMarkKernel, schema: GdMarkSchema },
  { code: GdAccumulateKernel, schema: GdAccumulateBricksSchema, defines: { dBricks: true } },
  { code: GdGroupKernel, schema: GdGroupBricksSchema, defines: { dBricks: true } },
  { code: GdBrickWriteKernel, schema: GdBrickWriteSchema },
  { code: SesBrickKeptKernel, schema: SesBrickKeptSchema },
  { code: SesBrickBasesKernel, schema: SesBrickBasesSchema },
  { code: SesBrickSegmentSlotsKernel, schema: SesBrickSegmentSlotsSchema },
  { code: SesBrickSegmentsKernel, schema: SesBrickSegmentsSchema },
];

/**
 * Writes the density of `atoms` on `grid` into the rgba fp16 3d `texture`, defined to the grid size; with `growTexture`
 * only grown (a texture shared by grids of varying size, read by grid coordinates: the cells beyond the grid are left
 * as they were)
 */
export function computeGaussianDensity(
  compute: ComputeContext,
  atoms: GaussianDensityAtoms | GaussianDensityPackedAtoms,
  grid: GaussianDensityGrid,
  texture: Texture,
  options?: { growTexture?: boolean },
) {
  const { dim, box, resolution, smoothness, radiusFactor } = grid;
  const [dx, dy, dz] = dim;
  if (options?.growTexture) {
    const [w, h, d] = [texture.getWidth(), texture.getHeight(), texture.getDepth()];
    if (w < dx || h < dy || d < dz) texture.define(Math.max(w, dx), Math.max(h, dy), Math.max(d, dz));
  } else {
    texture.define(dx, dy, dz);
  }
  if (atoms.count === 0) return;

  const { count } = atoms;
  // of their own, not kept ones: those of an earlier density may not be submitted yet
  const created: StorageBuffer[] = [];
  const buffer = (byteLength: number, label: string) => {
    const b = compute.createBuffer(Math.max(4, byteLength), label);
    created.push(b);
    return b;
  };
  const atomBuffer = buffer(count * 16, 'gaussian density atoms');
  const groupBuffer = buffer(count * 4, 'gaussian density groups');
  let gatherKernel: ComputeKernel | undefined;
  if ('units' in atoms) {
    gatherKernel = compute.createKernel(GatherAtomsKernel, GatherAtomQuadsSchema, {
      ...writePackedAtoms(compute, atoms.units, atoms.store, buffer),
      dGroups: ValueCell.create(true),
      dQuads: ValueCell.create(true),
      uAtomCount: ValueCell.create(count),
      atoms: ValueCell.create(atomBuffer),
      quads: ValueCell.create(buffer(count * 8, 'gaussian density quads')),
      groups: ValueCell.create(groupBuffer),
    });
    compute.beginComputePass({ label: 'gaussian density atoms' });
    dispatchThreads(gatherKernel, count);
    compute.endComputePass();
  } else {
    const atomData = new Float32Array(count * 4);
    for (let i = 0; i < count; ++i) {
      atomData[i * 4] = atoms.positions[i * 3];
      atomData[i * 4 + 1] = atoms.positions[i * 3 + 1];
      atomData[i * 4 + 2] = atoms.positions[i * 3 + 2];
      atomData[i * 4 + 3] = atoms.radii[i];
    }
    atomBuffer.write(atomData);
    groupBuffer.write(atoms.groups);
  }

  const sliceSize = dx * dy * 4;
  const slabDepth = Math.min(dz, Math.floor(compute.maxStorageBufferSize / sliceSize));
  if (slabDepth < 1) throw new Error('a gaussian density slice exceeds the storage buffer limit');
  const slabSize = slabDepth * sliceSize;
  // kept between calls (see `getScratchBuffer`), cleared per slab
  const density = getScratchBuffer(compute, 'gaussian density', slabSize);
  const nearness = getScratchBuffer(compute, 'gaussian density nearness', slabSize);
  const winner = getScratchBuffer(compute, 'gaussian density winner', slabSize);

  const { footprint, zRange } = getGaussianDensityReach(atoms.maxRadius, resolution, smoothness, radiusFactor);

  const gridDim = ValueCell.create(Vec3.clone(dim));
  const slab = ValueCell.create(Vec2.create(0, slabDepth));
  const atomValues = {
    uGridDim: gridDim,
    uSlab: slab,
    uAtomCount: ValueCell.create(atoms.count),
    uFootprint: ValueCell.create(footprint),
    // packed ones are gathered from the box's corner
    uBboxMin: ValueCell.create('units' in atoms ? Vec3() : Vec3.clone(box.min)),
    uBboxSize: ValueCell.create(Vec3.sub(Vec3(), box.max, box.min)),
    uResolution: ValueCell.create(resolution),
    uRadiusFactorInv: ValueCell.create(1 / radiusFactor),
    uZRange: ValueCell.create(zRange),
    atoms: ValueCell.create(atomBuffer),
  };
  const accumulateKernel = compute.createKernel(GdAccumulateKernel, GdAccumulateSchema, {
    ...atomValues,
    uAlpha: ValueCell.create(smoothness),
    density: ValueCell.create(density),
    nearness: ValueCell.create(nearness),
  });
  const groupKernel = compute.createKernel(GdGroupKernel, GdGroupSchema, {
    ...atomValues,
    nearness: ValueCell.create(nearness),
    winner: ValueCell.create(winner),
  });
  const writeKernel = compute.createKernel(GdWriteKernel, GdWriteSchema, {
    uGridDim: gridDim,
    uSlab: slab,
    density: ValueCell.create(density),
    winner: ValueCell.create(winner),
    groups: ValueCell.create(groupBuffer),
    outDensity: ValueCell.create(texture),
  });

  const { x, y } = getDispatchSize(Math.ceil((atoms.count * footprint * footprint) / 64), MaxWorkgroups);
  for (let z = 0; z < dz; z += slabDepth) {
    // the clears end the open compute pass
    density.clear(0, slabSize);
    nearness.clear(0, slabSize);
    winner.clear(0, slabSize);
    const depth = Math.min(slabDepth, dz - z);
    ValueCell.update(slab, Vec2.set(slab.ref.value, z, depth));
    compute.beginComputePass({ label: 'gaussian density' });
    accumulateKernel.dispatch(x, y);
    groupKernel.dispatch(x, y);
    writeKernel.dispatch(Math.ceil(dx / 4), Math.ceil(dy / 4), Math.ceil(depth / 4));
    compute.endComputePass();
  }

  accumulateKernel.destroy();
  groupKernel.destroy();
  writeKernel.destroy();
  gatherKernel?.destroy();
  for (const b of created) b.destroy();
}

/**
 * The atoms of a batch's units stacked along z (`computeGaussianDensityBricks`): positions in the stacked grid's frame
 * (its first cell at the origin), each atom's quad center in its grid cells (`quads`: as its own unit's grid places
 * it, `computeGaussianDensity`'s), radii and groups
 */
export interface GaussianDensityBrickAtoms {
  count: number;
  positions: Float32Array;
  quads: Float32Array;
  radii: Float32Array;
  groups: Float32Array;
  maxRadius: number;
}

/** As `GaussianDensityBrickAtoms`, of units of packed atoms: decoded and stacked on the GPU (`atoms-gather`) */
export interface GaussianDensityPackedAtoms {
  count: number;
  maxRadius: number;
  units: readonly PackedAtomsUnit[];
  /** where the units' atoms are kept on the GPU; without, or without room there, uploaded for this density */
  store: PackedAtomStore | undefined;
}

/**
 * A unit of a batch: its bricks of the grid (`brickStart` to `brickEnd`, by index, x fastest: its own z slab, where its
 * atoms alone write) and its slots (`capacity`)
 */
export interface GaussianDensitySegment {
  brickStart: number;
  brickEnd: number;
  /** its slots: marked bricks beyond them left out, none taken of another segment's */
  capacity: number;
}

/**
 * The density of a batch's units in bricks: the `bricks` input of the marching cubes (`IsosurfaceInput`), per segment
 * its record (`table`, `MolecularSurfaceSegmentRecordBytes` a segment: its first kept slot, its kept and its marked
 * bricks first; read back with its extraction) and its extraction's dispatch (`args`, 12 bytes a segment); valid until
 * the next density
 */
export type GaussianDensityBricks = {
  readonly brickDim: Vec3;
  /** slots reserved: marked bricks beyond them were left out (their segments' records tell) */
  readonly capacity: number;
  readonly meta: StorageBuffer;
  readonly data: StorageBuffer;
  readonly args: StorageBuffer;
  readonly segments: {
    readonly table: StorageBuffer;
    readonly args: StorageBuffer;
    /** where the segments' kept slots start in `meta` (2 u32 a segment) */
    readonly metaSegments: number;
  };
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

/** The kernels per context, kept between densities (`KeptKernels`) */
const brickKernels = new WeakMap<ComputeContext, KeptKernels>();

function dispatchThreads(kernel: ComputeKernel, threads: number) {
  if (threads <= 0) return;
  const { x, y } = getDispatchSize(Math.ceil(threads / 64), MaxWorkgroups);
  kernel.dispatch(x, y);
}

type BrickAtoms = GaussianDensityBrickAtoms | GaussianDensityPackedAtoms;
type BrickGrid = { dim: Vec3; resolution: number; smoothness: number; radiusFactor: number };

/**
 * What a density in bricks starts with: its atoms' buffers, its bricks' flags and their prefix sum (`starts`: ends with
 * how many are marked), and `mark`, which writes them in the open compute pass (the flags cleared before it).
 * Undefined where the bricks exceed a storage buffer
 */
function prepareBricks(compute: ComputeContext, atoms: BrickAtoms, grid: BrickGrid) {
  const { dim, resolution, smoothness, radiusFactor } = grid;
  const n = atoms.count;
  const brickDim = Vec3.create(
    Math.ceil(dim[0] / BrickSize),
    Math.ceil(dim[1] / BrickSize),
    Math.ceil(dim[2] / BrickSize),
  );
  const count = brickDim[0] * brickDim[1] * brickDim[2];
  if ((count + 1) * 4 > compute.maxStorageBufferSize) return undefined;

  // the commands of an earlier density submitted: the buffers below are kept between densities, and a write goes ahead
  // of commands not yet submitted (`StorageBuffer.write`)
  compute.submit();
  const buffer = (byteLength: number, label: string) => getScratchBuffer(compute, label, Math.max(4, byteLength));
  const atomBuffer = buffer(n * 16, 'gaussian bricks atoms');
  const quadBuffer = buffer(n * 8, 'gaussian bricks quads');
  const groupBuffer = buffer(n * 4, 'gaussian bricks groups');
  const packed = 'units' in atoms ? writePackedAtoms(compute, atoms.units, atoms.store, buffer) : undefined;
  if (!('units' in atoms) && n > 0) {
    const { positions, quads, radii, groups } = atoms;
    const atomData = new Float32Array(n * 4);
    for (let i = 0; i < n; ++i) {
      atomData[4 * i] = positions[3 * i];
      atomData[4 * i + 1] = positions[3 * i + 1];
      atomData[4 * i + 2] = positions[3 * i + 2];
      atomData[4 * i + 3] = radii[i];
    }
    atomBuffer.write(atomData);
    quadBuffer.write(quads);
    groupBuffer.write(groups);
  }

  // a last 0: the starts end with the total
  const flags = buffer((count + 1) * 4, 'gaussian bricks flags');
  const starts = buffer((count + 1) * 4, 'gaussian bricks starts');

  let kept = brickKernels.get(compute);
  if (!kept) brickKernels.set(compute, (kept = new KeptKernels()));
  const kernels = kept;
  const kernel = (code: KernelCode, schema: KernelSchema, values: { [k: string]: ValueCell<any> }) =>
    kernels.get(compute, code.name, code, schema, values);

  const { footprint, zRange } = getGaussianDensityReach(atoms.maxRadius, resolution, smoothness, radiusFactor);
  const gridValues = {
    uGridDim: ValueCell.create(Vec3.clone(dim)),
    uAtomCount: ValueCell.create(n),
    uBboxMin: ValueCell.create(Vec3.create(0, 0, 0)),
    uResolution: ValueCell.create(resolution),
    uZRange: ValueCell.create(zRange),
    uBrickDim: ValueCell.create(brickDim),
    atoms: ValueCell.create(atomBuffer),
    quads: ValueCell.create(quadBuffer),
  };

  const mark = () => {
    if (packed) {
      const gather = kernel(GatherAtomsKernel, GatherAtomQuadsSchema, {
        dGroups: ValueCell.create(true),
        dQuads: ValueCell.create(true),
        ...packed,
        uAtomCount: ValueCell.create(n),
        atoms: ValueCell.create(atomBuffer),
        quads: ValueCell.create(quadBuffer),
        groups: ValueCell.create(groupBuffer),
      });
      dispatchThreads(gather, n);
    }
    dispatchThreads(kernel(GdMarkKernel, GdMarkSchema, { ...gridValues, brickFlags: ValueCell.create(flags) }), n);
    getPrefixSum(compute).run(flags, starts, count + 1);
  };
  return { n, brickDim, count, buffer, groupBuffer, flags, starts, kernel, footprint, gridValues, mark };
}

/**
 * How many bricks the footprints of `atoms` touch in `grid`, all of them one unit's: what a density of them needs
 * (`computeGaussianDensityBricks`'s `capacity`), read back; undefined where the bricks exceed a storage buffer
 */
export async function countGaussianDensityBricks(compute: ComputeContext, atoms: BrickAtoms, grid: BrickGrid) {
  const bricks = prepareBricks(compute, atoms, grid);
  if (!bricks) return;
  const { count, flags, starts, mark } = bricks;
  flags.clear(0, (count + 1) * 4);
  compute.beginComputePass({ label: 'gaussian density bricks count' });
  mark();
  compute.endComputePass();
  return new Uint32Array(await starts.readAsync(count * 4, 4))[0];
}

/**
 * The Gaussian density of a batch's units (`atoms`, stacked along z, the grid's `dim`, `resolution`, `smoothness` and
 * `radiusFactor` theirs), each its `segments`' bricks, into `capacity` bricks (`GaussianDensityBricks`): the bricks
 * the atoms' footprints touch marked (`gd-mark`) and slotted each in its segment's slots (a prefix sum,
 * `writeSegmentSlots`), the density and the nearest atom's group accumulated into the kept ones
 * (`computeGaussianDensity`'s kernels by slot), then written as the marching cubes read them. A segment whose marked
 * bricks exceed its slots is left incomplete (the other segments not: none takes another's slots). Its
 * commands recorded synchronously, nothing read back; undefined where the bricks exceed a storage buffer
 */
export function computeGaussianDensityBricks(
  compute: ComputeContext,
  atoms: BrickAtoms,
  grid: BrickGrid,
  segments: readonly GaussianDensitySegment[],
  capacity: number,
): GaussianDensityBricks | undefined {
  const { dim, resolution, smoothness, radiusFactor } = grid;
  const cells = capacity * BrickSize ** 3;
  // the values, then the groups (`gd-brick-write`)
  if (cells * 8 > compute.maxStorageBufferSize) return undefined;
  const bricks = prepareBricks(compute, atoms, grid);
  if (!bricks) return undefined;
  const { n, brickDim, count, buffer, groupBuffer, flags, starts, kernel, footprint, gridValues, mark } = bricks;
  // the counts, the table, the active list, then per segment its first kept slot and its kept bricks
  const metaSegments = 2 + count + capacity;
  const meta = buffer((metaSegments + 2 * segments.length) * 4, 'gaussian bricks meta');
  const density = buffer(cells * 8, 'gaussian bricks density');
  const nearness = buffer(cells * 4, 'gaussian bricks nearness');
  const winner = buffer(cells * 4, 'gaussian bricks winner');
  const args = buffer(12, 'gaussian bricks dispatch');
  const table = buffer(segments.length * MolecularSurfaceSegmentRecordBytes, 'gaussian bricks segments');
  const segmentArgs = buffer(segments.length * 12, 'gaussian bricks segment dispatch');
  // `ses-brick-segments`' check words: none here (the molecular surface's counters and neighbour total)
  const noCheck = buffer(24, 'gaussian bricks no check');

  // the clears end the open compute pass: all before it
  flags.clear(0, (count + 1) * 4);
  noCheck.clear(0, 24);
  if (cells > 0) {
    density.clear(0, cells * 4);
    nearness.clear(0, cells * 4);
    winner.clear(0, cells * 4);
  }

  compute.beginComputePass({ label: 'gaussian density bricks' });
  mark();
  // each segment its own slots: one short of them takes none of the others'
  const segmentValues = writeSegmentSlots(compute, kernel, getPrefixSum(compute), 'gaussian bricks', {
    ranges: segments,
    capacities: segments.map((s) => s.capacity),
    capacity,
    brickCount: count,
    metaSegments,
    flags,
    starts,
    meta,
    args,
  });
  const segmentsKernel = kernel(SesBrickSegmentsKernel, SesBrickSegmentsSchema, {
    ...segmentValues,
    uAtoms: ValueCell.create(0),
    brickStarts: ValueCell.create(starts),
    brickMeta: ValueCell.create(meta),
    counters: ValueCell.create(noCheck),
    nbOffsets: ValueCell.create(noCheck),
    segments: ValueCell.create(table),
    segmentArgs: ValueCell.create(segmentArgs),
  });
  dispatchThreads(segmentsKernel, segments.length);

  const atomValues = {
    ...gridValues,
    uSlab: ValueCell.create(Vec2.create(0, dim[2])),
    uFootprint: ValueCell.create(footprint),
    uBboxSize: ValueCell.create(Vec3.scale(Vec3(), dim, resolution)),
    uRadiusFactorInv: ValueCell.create(1 / radiusFactor),
    dBricks: ValueCell.create(true),
    brickMeta: ValueCell.create(meta),
  };
  const { x, y } = getDispatchSize(Math.ceil((n * footprint * footprint) / 64), MaxWorkgroups);
  if (n > 0) {
    kernel(GdAccumulateKernel, GdAccumulateBricksSchema, {
      ...atomValues,
      uAlpha: ValueCell.create(smoothness),
      density: ValueCell.create(density),
      nearness: ValueCell.create(nearness),
    }).dispatch(x, y);
    kernel(GdGroupKernel, GdGroupBricksSchema, {
      ...atomValues,
      nearness: ValueCell.create(nearness),
      winner: ValueCell.create(winner),
    }).dispatch(x, y);
  }
  kernel(GdBrickWriteKernel, GdBrickWriteSchema, {
    uCells: ValueCell.create(cells),
    brickMeta: ValueCell.create(meta),
    winner: ValueCell.create(winner),
    groups: ValueCell.create(groupBuffer),
    density: ValueCell.create(density),
  }).dispatchIndirect(args, 0);
  compute.endComputePass();

  return { brickDim, capacity, meta, data: density, args, segments: { table, args: segmentArgs, metaSegments } };
}
