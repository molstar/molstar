/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { Box3D } from '@molstar/core/math/geometry';
import { BlobEMeansBatches } from '@molstar/core/math/geometry/blob-surface';
import { DefaultEMeans3DOptions, eMeansEpochKey, eMeansStep } from '@molstar/core/math/geometry/kmeans';
import { getGridLookup3DLayout } from '@molstar/core/math/geometry/lookup3d/grid';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { ValueCell } from '@molstar/core/util';
import {
  type ComputeContext,
  type ComputeKernel,
  KernelCode,
  type KernelRequest,
  type KernelSchema,
  type StorageBuffer,
  StorageBufferSpec,
} from '../compute.js';
import { UniformSpec } from '../renderable/schema.js';
import type { GaussianDensityBricks } from './gaussian-density.js';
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
import { IsosurfaceBrickSize } from './marching-cubes/compute.js';
import { createPrefixSum, getDispatchSize, PrefixSumKernels } from './prefix-sum.js';
import { getScratchBuffer } from './scratch.js';

import '../extend/blob-surface.wgsl-programs.js';
import {
  BlobShDegreeBound,
  BlobShFitMaxDegree,
  BlobShFitWorkgroupSize,
  getBlobShFitLayout,
  getBlobShKernelNames,
} from './blob-sh-layout.js';

const ThreadWorkgroupSize = 64;
const MaxWorkgroups = 65535;

export const BlobBinKernel = KernelCode('blob-bin', [ThreadWorkgroupSize]);
export const BlobScatterKernel = KernelCode('blob-scatter', [ThreadWorkgroupSize]);
export const BlobOccupiedKernel = KernelCode('blob-occupied', [ThreadWorkgroupSize]);
export const BlobBinsKernel = KernelCode('blob-bins', [ThreadWorkgroupSize]);
export const BlobBinArgsKernel = KernelCode('blob-bin-args', [1]);
export const BlobSeedsKernel = KernelCode('blob-seeds', [256]);
export const BlobCentreBinKernel = KernelCode('blob-centre-bin', [ThreadWorkgroupSize]);
export const BlobAssignKernel = KernelCode('blob-assign', [ThreadWorkgroupSize]);
export const BlobCountKernel = KernelCode('blob-count', [ThreadWorkgroupSize]);
export const BlobRangesKernel = KernelCode('blob-ranges', [ThreadWorkgroupSize]);
export const BlobFitKernel = KernelCode('blob-fit', [256]);
export const BlobFitShKernel = KernelCode('blob-fit-sh', [BlobShFitWorkgroupSize]);
export const BlobBatchKeyKernel = KernelCode('blob-batch-key', [ThreadWorkgroupSize]);
export const BlobBatchArgsKernel = KernelCode('blob-batch-args', [ThreadWorkgroupSize]);
export const BlobBatchAssignKernel = KernelCode('blob-batch-assign', [ThreadWorkgroupSize]);
export const BlobBatchCountKernel = KernelCode('blob-batch-count', [ThreadWorkgroupSize]);
export const BlobBatchScatterKernel = KernelCode('blob-batch-scatter', [ThreadWorkgroupSize]);
export const BlobBatchUpdateKernel = KernelCode('blob-batch-update', [ThreadWorkgroupSize]);
export const BlobFieldMarkKernel = KernelCode('blob-field-mark', [ThreadWorkgroupSize]);
export const BlobFieldGroupsKernel = KernelCode('blob-field-groups', [ThreadWorkgroupSize]);
export const BlobFieldFillKernel = KernelCode('blob-field-fill', [ThreadWorkgroupSize]);
export const BlobFieldRecordsKernel = KernelCode('blob-field-records', [ThreadWorkgroupSize]);

/** the segments' grids, `BlobGridSegmentWords` (three `vec4<u32>`) a segment */
const SegmentsSchema = {
  uSegmentCount: UniformSpec('i'),
  segments: StorageBufferSpec('vec4<u32>', 'read'),
};

export const BlobBinSchema = {
  ...SegmentsSchema,
  uCount: UniformSpec('i'),
  /** position and radius per atom */
  atoms: StorageBufferSpec('vec4<f32>', 'read'),
  atomCell: StorageBufferSpec('u32', 'read-write'),
  atomRank: StorageBufferSpec('u32', 'read-write'),
  cellCounts: StorageBufferSpec('atomic<u32>', 'read-write'),
  assignment: StorageBufferSpec('u32', 'read-write'),
};

/** Items (atoms, centres) into their cells' places, by their cell and rank */
export const BlobScatterSchema = {
  uCount: UniformSpec('i'),
  atomCell: StorageBufferSpec('u32', 'read'),
  atomRank: StorageBufferSpec('u32', 'read'),
  cellStarts: StorageBufferSpec('u32', 'read'),
  sorted: StorageBufferSpec('u32', 'read-write'),
};

export const BlobOccupiedSchema = {
  uCellCount: UniformSpec('i'),
  cellCounts: StorageBufferSpec('u32', 'read'),
  occupied: StorageBufferSpec('u32', 'read-write'),
};

export const BlobBinsSchema = {
  ...SegmentsSchema,
  uCellCount: UniformSpec('i'),
  cellCounts: StorageBufferSpec('u32', 'read'),
  cellStarts: StorageBufferSpec('u32', 'read'),
  binIndex: StorageBufferSpec('u32', 'read'),
  bins: StorageBufferSpec('vec2<u32>', 'read-write'),
  binSegments: StorageBufferSpec('u32', 'read-write'),
};

export const BlobBinArgsSchema = {
  uMaxWorkgroups: UniformSpec('i'),
  binTotal: StorageBufferSpec('u32', 'read'),
  binCount: StorageBufferSpec('u32', 'read-write'),
  args: StorageBufferSpec('u32', 'read-write'),
};

export const BlobSeedsSchema = {
  atoms: StorageBufferSpec('vec4<f32>', 'read'),
  bins: StorageBufferSpec('vec2<u32>', 'read'),
  binCount: StorageBufferSpec('u32', 'read'),
  sorted: StorageBufferSpec('u32', 'read-write'),
  means: StorageBufferSpec('vec4<f32>', 'read-write'),
  assignment: StorageBufferSpec('u32', 'read-write'),
};

export const BlobCentreBinSchema = {
  ...SegmentsSchema,
  uCount: UniformSpec('i'),
  means: StorageBufferSpec('vec4<f32>', 'read'),
  binSegments: StorageBufferSpec('u32', 'read'),
  binCount: StorageBufferSpec('u32', 'read'),
  centreCell: StorageBufferSpec('u32', 'read-write'),
  centreRank: StorageBufferSpec('u32', 'read-write'),
  centreCounts: StorageBufferSpec('atomic<u32>', 'read-write'),
};

export const BlobAssignSchema = {
  ...SegmentsSchema,
  uCount: UniformSpec('i'),
  atoms: StorageBufferSpec('vec4<f32>', 'read'),
  means: StorageBufferSpec('vec4<f32>', 'read'),
  centreStarts: StorageBufferSpec('u32', 'read'),
  centreSorted: StorageBufferSpec('u32', 'read'),
  assignment: StorageBufferSpec('u32', 'read-write'),
};

export const BlobCountSchema = {
  uCount: UniformSpec('i'),
  assignment: StorageBufferSpec('u32', 'read'),
  atomRank: StorageBufferSpec('u32', 'read-write'),
  clusterCounts: StorageBufferSpec('atomic<u32>', 'read-write'),
};

export const BlobRangesSchema = {
  uCount: UniformSpec('i'),
  binCount: StorageBufferSpec('u32', 'read'),
  clusterStarts: StorageBufferSpec('u32', 'read'),
  clusterCounts: StorageBufferSpec('u32', 'read'),
  bins: StorageBufferSpec('vec2<u32>', 'read-write'),
};

export const BlobFitSchema = {
  uRadiusOffset: UniformSpec('f'),
  atoms: StorageBufferSpec('vec4<f32>', 'read'),
  bins: StorageBufferSpec('vec2<u32>', 'read'),
  binCount: StorageBufferSpec('u32', 'read'),
  sorted: StorageBufferSpec('u32', 'read'),
  means: StorageBufferSpec('vec4<f32>', 'read'),
  blobs: StorageBufferSpec('vec4<f32>', 'read-write'),
  blobAtoms: StorageBufferSpec('u32', 'read-write'),
};

export const BlobFitShSchema = {
  uRadiusOffset: UniformSpec('f'),
  uDegree: UniformSpec('i'),
  uRegularization: UniformSpec('f'),
  uBlobVec4s: UniformSpec('i'),
  atoms: StorageBufferSpec('vec4<f32>', 'read'),
  bins: StorageBufferSpec('vec2<u32>', 'read'),
  binCount: StorageBufferSpec('u32', 'read'),
  sorted: StorageBufferSpec('u32', 'read'),
  means: StorageBufferSpec('vec4<f32>', 'read'),
  blobs: StorageBufferSpec('vec4<f32>', 'read-write'),
  blobAtoms: StorageBufferSpec('u32', 'read-write'),
};

export const BlobBatchKeySchema = {
  ...SegmentsSchema,
  uCount: UniformSpec('i'),
  /** `eMeansEpochKey`, its bits */
  uEpochKey: UniformSpec('i'),
  uBatches: UniformSpec('i'),
  assignment: StorageBufferSpec('u32', 'read'),
  atomCell: StorageBufferSpec('u32', 'read-write'),
  atomRank: StorageBufferSpec('u32', 'read-write'),
  batchCounts: StorageBufferSpec('atomic<u32>', 'read-write'),
};

export const BlobBatchArgsSchema = {
  uBatches: UniformSpec('i'),
  uMaxWorkgroups: UniformSpec('i'),
  batchStarts: StorageBufferSpec('u32', 'read'),
  batchArgs: StorageBufferSpec('u32', 'read-write'),
};

/** a batch's atoms: `batchOrder` from the batch's start (`batchStarts`, one past the last batch: the end) */
const BatchSchema = {
  uBatch: UniformSpec('i'),
  batchStarts: StorageBufferSpec('u32', 'read'),
  batchOrder: StorageBufferSpec('u32', 'read'),
};

export const BlobBatchAssignSchema = {
  ...SegmentsSchema,
  ...BatchSchema,
  atoms: StorageBufferSpec('vec4<f32>', 'read'),
  means: StorageBufferSpec('vec4<f32>', 'read'),
  centreStarts: StorageBufferSpec('u32', 'read'),
  centreSorted: StorageBufferSpec('u32', 'read'),
  assignment: StorageBufferSpec('u32', 'read-write'),
};

export const BlobBatchCountSchema = {
  ...BatchSchema,
  assignment: StorageBufferSpec('u32', 'read'),
  atomRank: StorageBufferSpec('u32', 'read-write'),
  clusterCounts: StorageBufferSpec('atomic<u32>', 'read-write'),
};

export const BlobBatchScatterSchema = {
  ...BatchSchema,
  assignment: StorageBufferSpec('u32', 'read'),
  atomRank: StorageBufferSpec('u32', 'read'),
  clusterStarts: StorageBufferSpec('u32', 'read'),
  sorted: StorageBufferSpec('u32', 'read-write'),
};

export const BlobBatchUpdateSchema = {
  uAlpha: UniformSpec('f'),
  atoms: StorageBufferSpec('vec4<f32>', 'read'),
  bins: StorageBufferSpec('vec2<u32>', 'read'),
  binCount: StorageBufferSpec('u32', 'read'),
  sorted: StorageBufferSpec('u32', 'read-write'),
  means: StorageBufferSpec('vec4<f32>', 'read-write'),
  /** per cluster: its running count (e-means' `N`) */
  weights: StorageBufferSpec('f32', 'read-write'),
};

/** the fields' grids, three `vec4<u32>` a segment (`BlobClustering.field`) */
const FieldSegmentsSchema = {
  uResolution: UniformSpec('f'),
  fieldSegments: StorageBufferSpec('vec4<u32>', 'read'),
};

export const BlobFieldMarkSchema = {
  ...FieldSegmentsSchema,
  uCount: UniformSpec('i'),
  uBlobVec4s: UniformSpec('i'),
  uBrickDim: UniformSpec('iv3'),
  binCount: StorageBufferSpec('u32', 'read'),
  binSegments: StorageBufferSpec('u32', 'read'),
  blobs: StorageBufferSpec('vec4<f32>', 'read'),
  blobAtoms: StorageBufferSpec('u32', 'read'),
  fieldRecords: StorageBufferSpec('atomic<u32>', 'read-write'),
  brickFlags: StorageBufferSpec('u32', 'read-write'),
};

export const BlobFieldGroupsSchema = {
  ...FieldSegmentsSchema,
  uCount: UniformSpec('i'),
  /** the atoms' groups from `atomGroups`, else their indices in their segments */
  uMapped: UniformSpec('i'),
  binCount: StorageBufferSpec('u32', 'read'),
  binSegments: StorageBufferSpec('u32', 'read'),
  blobAtoms: StorageBufferSpec('u32', 'read'),
  atomGroups: StorageBufferSpec('u32', 'read'),
  blobGroups: StorageBufferSpec('u32', 'read-write'),
};

export const BlobFieldFillSchema = {
  ...SegmentsSchema,
  ...FieldSegmentsSchema,
  uAlpha: UniformSpec('f'),
  /** the blobs' spherical-harmonics degree, -1 ellipsoids */
  uDegree: UniformSpec('i'),
  uBlobVec4s: UniformSpec('i'),
  /** the reserved slots' cells: the groups follow the values */
  uCells: UniformSpec('i'),
  /** where the kept slots' bricks start in `brickMeta` */
  uMetaSlots: UniformSpec('i'),
  uBrickDim: UniformSpec('iv3'),
  brickMeta: StorageBufferSpec('u32', 'read'),
  centreStarts: StorageBufferSpec('u32', 'read'),
  centreSorted: StorageBufferSpec('u32', 'read'),
  blobs: StorageBufferSpec('vec4<f32>', 'read'),
  /** per blob its group (`blob-field-groups`) */
  blobGroups: StorageBufferSpec('u32', 'read'),
  data: StorageBufferSpec('u32', 'read-write'),
};

export const BlobFieldRecordsSchema = {
  uSegmentCount: UniformSpec('i'),
  segmentTable: StorageBufferSpec('u32', 'read'),
  fieldRecords: StorageBufferSpec('u32', 'read-write'),
  fieldSegments: StorageBufferSpec('vec4<u32>', 'read-write'),
};

/** `vec4<f32>` of an ellipsoid blob (`BlobFitResult.blobs`) */
export const BlobVec4s = 5;
/**
 * The largest spherical-harmonics degree of `compute`'s fits: their normal equations within its workgroup memory
 * (`getBlobShFitLayout`): 6 in WebGPU's guaranteed 16,384 B, 8 in 32 KiB, 10 in 48 KiB
 */
export function getBlobShMaxDegree(compute: Pick<ComputeContext, 'maxWorkgroupStorageSize'>) {
  let degree = BlobShFitMaxDegree;
  while (
    degree < BlobShDegreeBound &&
    getBlobShFitLayout(degree + 1, BlobShFitWorkgroupSize).workgroupBytes <= compute.maxWorkgroupStorageSize
  ) {
    ++degree;
  }
  return degree;
}

/** The kernels compiled for a degree past `BlobShFitMaxDegree`, by degree */
const BlobShKernels = new Map<number, { readonly fit: KernelCode; readonly fill: KernelCode }>();

/**
 * The fit and field kernels of spherical harmonics of `degree` (-1: ellipsoids, `getBlobShKernelNames`): the default
 * ones (prepared with the others, `BlobClusteringKernels`) up to `BlobShFitMaxDegree`, else those compiled for the
 * degree (on first use)
 */
export function getBlobShKernels(degree: number) {
  if (degree <= BlobShFitMaxDegree) return BlobShDefaultKernels;
  let kernels = BlobShKernels.get(degree);
  if (!kernels) {
    const names = getBlobShKernelNames(degree);
    kernels = {
      fit: KernelCode(names.fit, [BlobShFitWorkgroupSize]),
      fill: KernelCode(names.fill, [ThreadWorkgroupSize]),
    };
    BlobShKernels.set(degree, kernels);
  }
  return kernels;
}
const BlobShDefaultKernels = { fit: BlobFitShKernel, fill: BlobFieldFillKernel } as const;
/** `vec4<f32>` of a blob: an ellipsoid's, or a spherical-harmonics blob's of `degree` (its coefficients after) */
export function getBlobVec4s(degree?: number) {
  return degree === undefined ? BlobVec4s : BlobVec4s + Math.ceil((degree + 1) ** 2 / 4);
}
/** A spherical-harmonics shape of the GPU's fits: `degree` up to `getBlobShMaxDegree`, `regularization` above 0 */
export interface BlobShShape {
  readonly degree: number;
  readonly regularization: number;
}

/** The kernels of the clustering and the fits, see `ComputeContext.prepareKernels` */
export const BlobClusteringKernels: readonly KernelRequest[] = [
  { code: BlobBinKernel, schema: BlobBinSchema },
  { code: BlobScatterKernel, schema: BlobScatterSchema },
  { code: BlobOccupiedKernel, schema: BlobOccupiedSchema },
  { code: BlobBinsKernel, schema: BlobBinsSchema },
  { code: BlobBinArgsKernel, schema: BlobBinArgsSchema },
  { code: BlobSeedsKernel, schema: BlobSeedsSchema },
  { code: BlobCentreBinKernel, schema: BlobCentreBinSchema },
  { code: BlobAssignKernel, schema: BlobAssignSchema },
  { code: BlobCountKernel, schema: BlobCountSchema },
  { code: BlobRangesKernel, schema: BlobRangesSchema },
  { code: BlobFitKernel, schema: BlobFitSchema },
  { code: BlobFitShKernel, schema: BlobFitShSchema },
  { code: BlobBatchKeyKernel, schema: BlobBatchKeySchema },
  { code: BlobBatchArgsKernel, schema: BlobBatchArgsSchema },
  { code: BlobBatchAssignKernel, schema: BlobBatchAssignSchema },
  { code: BlobBatchCountKernel, schema: BlobBatchCountSchema },
  { code: BlobBatchScatterKernel, schema: BlobBatchScatterSchema },
  { code: BlobBatchUpdateKernel, schema: BlobBatchUpdateSchema },
  { code: BlobFieldMarkKernel, schema: BlobFieldMarkSchema },
  { code: BlobFieldGroupsKernel, schema: BlobFieldGroupsSchema },
  { code: BlobFieldFillKernel, schema: BlobFieldFillSchema },
  { code: BlobFieldRecordsKernel, schema: BlobFieldRecordsSchema },
  { code: SesBrickKeptKernel, schema: SesBrickKeptSchema },
  { code: SesBrickBasesKernel, schema: SesBrickBasesSchema },
  { code: SesBrickSegmentSlotsKernel, schema: SesBrickSegmentSlotsSchema },
  { code: SesBrickSegmentsKernel, schema: SesBrickSegmentsSchema },
  ...PrefixSumKernels,
];

export function isBlobClusteringSupported(compute: ComputeContext) {
  return BlobClusteringKernels.every((k) => compute.isKernelSupported(k.code, k.schema));
}

/** A unit's atoms in the batch, `atomCount` from `atomStart` (segments in ascending order), and their bounding box */
export interface BlobGridSegment {
  readonly atomStart: number;
  readonly atomCount: number;
  readonly box: Box3D;
}

/** The grid cells and atoms of a clustering's segments (`getBlobClusteringBytes`), summed over a stack's */
export interface BlobClusteringSize {
  cells: number;
  atoms: number;
}

/** The grid cells of a segment of `atomCount` atoms in `box` (`getBlobGridSegmentRecords`), its atoms */
export function getBlobClusteringSize(box: Box3D, atomCount: number, blobSize: number): BlobClusteringSize {
  if (atomCount === 0) return { cells: 0, atoms: 0 };
  const { size } = getGridLookup3DLayout(box, Vec3.create(blobSize, blobSize, blobSize), atomCount);
  return { cells: size[0] * size[1] * size[2], atoms: atomCount };
}

/**
 * The largest buffer of a clustering, its fits and their field's groups (`createBlobClustering`) for `size`: the atoms
 * (16 B each), the cells' (4 B), the blobs' (`getBlobVec4s` of `degree`, for as many groups as cells or atoms)
 */
export function getBlobClusteringBytes({ cells, atoms }: BlobClusteringSize, degree?: number) {
  return Math.max(16 * atoms, 4 * (cells + 1), 16 * getBlobVec4s(degree) * Math.min(cells, atoms));
}

/** u32 words of a segment's record (`BlobBinSchema.segments`) */
export const BlobGridSegmentWords = 12;

/**
 * The segments' records and their total cell count: a grid a segment, its bins of `blobSize` as `GridLookup3D`'s
 * (the CPU's grid grouping), its cells after the previous segment's
 */
export function getBlobGridSegmentRecords(segments: readonly BlobGridSegment[], blobSize: number) {
  const records = new Uint32Array(segments.length * BlobGridSegmentWords);
  const floats = new Float32Array(records.buffer);
  let cellCount = 0;
  const cellSize = Vec3.create(blobSize, blobSize, blobSize);
  segments.forEach((segment, k) => {
    const { expandedBox, delta, size } = getGridLookup3DLayout(segment.box, cellSize, segment.atomCount);
    const { min } = expandedBox;
    const o = k * BlobGridSegmentWords;
    floats[o] = min[0];
    floats[o + 1] = min[1];
    floats[o + 2] = min[2];
    records[o + 3] = cellCount;
    floats[o + 4] = 1 / delta[0];
    floats[o + 5] = 1 / delta[1];
    floats[o + 6] = 1 / delta[2];
    records[o + 7] = segment.atomStart;
    records[o + 8] = size[0];
    records[o + 9] = size[1];
    records[o + 10] = size[2];
    records[o + 11] = segment.atomStart + segment.atomCount;
    cellCount += size[0] * size[1] * size[2];
  });
  return { records, cellCount };
}

/** The atoms' groups of a batch, on the GPU (valid until the next run) */
export interface BlobClusteringResult {
  /** the atoms (indices into the batch's) ordered by group, by index within a group */
  readonly sorted: StorageBuffer;
  /**
   * per group (`vec2<u32>`): its first place in `sorted` and its atom count (none for a cluster that emptied); by
   * segment, then by the cell of the bin that seeded it
   */
  readonly groups: StorageBuffer;
  /** per group (`vec4<f32>`): the mean of its atoms' positions and the atom count (an emptied cluster's last mean) */
  readonly means: StorageBuffer;
  /** the group count, a u32 */
  readonly groupCount: StorageBuffer;
  /** per atom: its group, `0xffffffff` for none (a non-finite coordinate, in no segment) */
  readonly assignment: StorageBuffer;
  /** the most groups there can be: the length `groups` and `means` are allocated for */
  readonly maxGroupCount: number;
}

/** The blobs of a clustering's groups, on the GPU (valid until the next run) */
export interface BlobFitResult {
  /**
   * per group (`vec4s` `vec4<f32>`, by group as `BlobClusteringResult.groups`): its centre and largest semi-axis (a
   * spherical-harmonics blob's largest radius); an ellipsoid's each axis (unit, largest first) over its semi-axis and
   * the semi-axis: the blob's `q = Σ (d · w)²` of an offset `d` from the centre (a spherical-harmonics blob's unused);
   * the half-widths of its box at the density's cutoff (2); a spherical-harmonics blob's coefficients after, four a
   * `vec4` (`fitSphericalHarmonics`' order)
   */
  readonly blobs: StorageBuffer;
  /** `vec4<f32>` a blob (`getBlobVec4s`) */
  readonly vec4s: number;
  /** the spherical-harmonics degree, -1 ellipsoids */
  readonly degree: number;
  /** per group: the atom nearest its centre (the blob's group), `0xffffffff` for an empty group: no blob */
  readonly blobAtoms: StorageBuffer;
}

/** A segment's grid of the field (`BlobClustering.field`), in a batch's bricks stacked along z */
export interface BlobFieldSegment {
  /** its first point: on the world lattice of the resolution (`getBlobGridLayout`), as the CPU's */
  readonly min: Vec3;
  readonly dim: Vec3;
  /** its first brick along z in the stacked grid: its bricks from there to the next segment's */
  readonly originZ: number;
  /** its slots: marked bricks beyond them left out, none taken of another segment's */
  readonly capacity: number;
}

/** Words of a segment's record (`BlobDensityBricks.records`) */
export const BlobFieldRecordWords = MolecularSurfaceSegmentRecordBytes / 4;
/** The offset of a record's cell range (`readBlobFieldRecord`) */
const RangeBias = 1 << 30;

/**
 * The field of a batch's blobs in bricks, as the Gaussian surface's (`GaussianDensityBricks`: the `bricks` input of the
 * marching cubes), and per segment its record (`records`, `BlobFieldRecordWords` a segment, read back with its
 * extraction: `readBlobFieldRecord`)
 */
export type BlobDensityBricks = GaussianDensityBricks & { readonly records: StorageBuffer };

/**
 * A segment's record: its kept and marked bricks, and its blobs' cells (`[beg, end)`, of its grid: all of them within
 * it unless the blobs reach past it) and largest pad; no blobs: `beg` above `end`
 */
export function readBlobFieldRecord(words: Uint32Array, offset = 0) {
  const w = (k: number) => words[offset + k];
  const beg = Vec3.create(RangeBias - w(3), RangeBias - w(4), RangeBias - w(5));
  const end = Vec3.create(w(6) - RangeBias, w(7) - RangeBias, w(8) - RangeBias);
  const maxPad = new Float32Array(new Uint32Array([w(9)]).buffer)[0];
  return { kept: w(1), marked: w(2), beg, end, maxPad };
}

export interface BlobClustering {
  /**
   * Groups the atoms of each segment as the CPU's blob grouping: bins of `blobSize` (`grid`, as
   * `getGridLookup3DLayout` lays them out), then `iterations` passes seeded by the bins' means: Lloyd passes
   * (`clustering`: `kMeans3D` without reseeding empty clusters, its early stop a fixed point the passes past it keep)
   * or e-means epochs (`emeans`: `eMeans3D` as the blob grouping runs it, `BlobEMeansBatches` batches an epoch, no
   * revival; the groups those of the last epoch's assignment). In its own compute passes, not submitted; nothing is
   * read back. An atom with a non-finite coordinate is in no group. None for no atoms, or buffers past a storage
   * buffer (`getBlobClusteringBytes`)
   */
  run: (
    atoms: StorageBuffer,
    segments: readonly BlobGridSegment[],
    blobSize: number,
    iterations?: number,
    method?: 'clustering' | 'emeans',
  ) => BlobClusteringResult | undefined;
  /**
   * The blob of each group of the last run, as the CPU's fit (`fitBlobs`): an ellipsoid (`shape` `ellipsoid`), or of
   * `sh` spherical harmonics (`shape` `sh`, in f32: within its rounding of the CPU's); the atoms' radii (`atoms`' `w`)
   * plus `radiusOffset`; in its own compute pass, not submitted
   */
  fit: (radiusOffset: number, sh?: BlobShShape) => BlobFitResult;
  /**
   * The field of the last fit's blobs (`computeBlobSurface`'s: per cell the sum of `exp(-smoothness q)` within the
   * cutoff, the group of the largest) in `capacity` bricks of `brickDim` (8 cells a side), each segment of the last run
   * its grid (`segments`, in its order): the bricks its blobs' cells touch (grown by two) marked and slotted in its
   * slots, filled; in its own compute pass, not submitted, nothing read back. Its bricks in scratch buffers
   * (`getScratchBuffer`): read in commands recorded without awaiting after it. Undefined where the bricks exceed a
   * storage buffer
   */
  field: (
    layout: { brickDim: Vec3; segments: readonly BlobFieldSegment[]; capacity: number },
    resolution: number,
    smoothness: number,
    /** per atom of the batch its group in the field, else its index in its segment */
    atomGroups?: StorageBuffer,
  ) => BlobDensityBricks | undefined;
  /** its buffers released (made again by the next run), its kernels kept: after the last run's commands are recorded */
  releaseBuffers: () => void;
  destroy: () => void;
}

export function createBlobClustering(compute: ComputeContext): BlobClustering {
  const placeholder = compute.createBuffer(16, 'blob clustering placeholder');
  const buffers = new Map<string, StorageBuffer>();
  /** a buffer of at least `byteLength`, grown as needed */
  const buffer = (name: string, byteLength: number) => {
    let b = buffers.get(name);
    if (!b || b.byteLength < byteLength) {
      b?.destroy();
      b = compute.createBuffer(Math.max(16, byteLength), `blob clustering ${name}`);
      buffers.set(name, b);
    }
    return b;
  };
  const cell = (value: number | StorageBuffer = placeholder) => ValueCell.create(value) as ValueCell<any>;
  const values = <S extends object>(schema: S) =>
    Object.fromEntries(
      Object.entries(schema as { [k: string]: { type: string } }).map(([k, spec]) => [
        k,
        cell(spec.type === 'storage-buffer' ? placeholder : 0),
      ]),
    ) as { [K in keyof S]: ValueCell<any> };

  const binValues = values(BlobBinSchema);
  const scatterValues = values(BlobScatterSchema);
  const occupiedValues = values(BlobOccupiedSchema);
  const binsValues = values(BlobBinsSchema);
  const argsValues = values(BlobBinArgsSchema);
  const seedsValues = values(BlobSeedsSchema);
  const centreBinValues = values(BlobCentreBinSchema);
  const centreScatterValues = values(BlobScatterSchema);
  const assignValues = values(BlobAssignSchema);
  const countValues = values(BlobCountSchema);
  const clusterScatterValues = values(BlobScatterSchema);
  const rangesValues = values(BlobRangesSchema);
  const fitValues = values(BlobFitSchema);
  /** the spherical-harmonics fits' kernels, by their code (a degree past `BlobShFitMaxDegree` its own) */
  const fitShKernels = new Map<KernelCode, { kernel: ComputeKernel; values: { [k: string]: ValueCell<any> } }>();
  const getFitShKernel = (code: KernelCode) => {
    let k = fitShKernels.get(code);
    if (!k) {
      const v = values(BlobFitShSchema);
      k = { kernel: compute.createKernel(code, BlobFitShSchema, v), values: v };
      fitShKernels.set(code, k);
    }
    return k;
  };
  const batchKeyValues = values(BlobBatchKeySchema);
  const batchScatterOrderValues = values(BlobScatterSchema);
  const batchArgsValues = values(BlobBatchArgsSchema);
  const batchAssignValues = values(BlobBatchAssignSchema);
  const batchCountValues = values(BlobBatchCountSchema);
  const batchScatterValues = values(BlobBatchScatterSchema);
  const batchUpdateValues = values(BlobBatchUpdateSchema);
  ValueCell.update(argsValues.uMaxWorkgroups, MaxWorkgroups);
  ValueCell.update(batchArgsValues.uMaxWorkgroups, MaxWorkgroups);

  const bin = compute.createKernel(BlobBinKernel, BlobBinSchema, binValues);
  const scatter = compute.createKernel(BlobScatterKernel, BlobScatterSchema, scatterValues);
  const occupied = compute.createKernel(BlobOccupiedKernel, BlobOccupiedSchema, occupiedValues);
  const bins = compute.createKernel(BlobBinsKernel, BlobBinsSchema, binsValues);
  const args = compute.createKernel(BlobBinArgsKernel, BlobBinArgsSchema, argsValues);
  const seeds = compute.createKernel(BlobSeedsKernel, BlobSeedsSchema, seedsValues);
  const centreBin = compute.createKernel(BlobCentreBinKernel, BlobCentreBinSchema, centreBinValues);
  const centreScatter = compute.createKernel(BlobScatterKernel, BlobScatterSchema, centreScatterValues);
  const assign = compute.createKernel(BlobAssignKernel, BlobAssignSchema, assignValues);
  const count = compute.createKernel(BlobCountKernel, BlobCountSchema, countValues);
  const clusterScatter = compute.createKernel(BlobScatterKernel, BlobScatterSchema, clusterScatterValues);
  const ranges = compute.createKernel(BlobRangesKernel, BlobRangesSchema, rangesValues);
  const fitKernel = compute.createKernel(BlobFitKernel, BlobFitSchema, fitValues);
  const batchKey = compute.createKernel(BlobBatchKeyKernel, BlobBatchKeySchema, batchKeyValues);
  const batchScatterOrder = compute.createKernel(BlobScatterKernel, BlobScatterSchema, batchScatterOrderValues);
  const batchArgs = compute.createKernel(BlobBatchArgsKernel, BlobBatchArgsSchema, batchArgsValues);
  const batchAssign = compute.createKernel(BlobBatchAssignKernel, BlobBatchAssignSchema, batchAssignValues);
  const batchCount = compute.createKernel(BlobBatchCountKernel, BlobBatchCountSchema, batchCountValues);
  const batchScatter = compute.createKernel(BlobBatchScatterKernel, BlobBatchScatterSchema, batchScatterValues);
  const batchUpdate = compute.createKernel(BlobBatchUpdateKernel, BlobBatchUpdateSchema, batchUpdateValues);
  const kernels = [bin, scatter, occupied, bins, args, seeds, centreBin, centreScatter, assign, count, clusterScatter];
  kernels.push(ranges, fitKernel, batchKey, batchScatterOrder, batchArgs, batchAssign, batchCount, batchScatter);
  kernels.push(batchUpdate);
  /** the last run's groups and the dispatch of a workgroup a group, its segments and grids */
  let lastRun:
    | {
        result: BlobClusteringResult;
        atoms: StorageBuffer;
        args: StorageBuffer;
        segments: readonly BlobGridSegment[];
        segmentBuffer: StorageBuffer;
        binSegments: StorageBuffer;
        cellCount: number;
      }
    | undefined;
  let lastFit: BlobFitResult | undefined;
  const fieldKernels = new KeptKernels();
  const keptKernel = (code: KernelCode, schema: KernelSchema, values: { [k: string]: ValueCell<any> }) =>
    fieldKernels.get(compute, code.name, code, schema, values);
  const prefixSum = createPrefixSum(compute, MaxWorkgroups);

  function set(values: { [k: string]: ValueCell<any> }, update: { [k: string]: number | StorageBuffer }) {
    for (const k of Object.keys(update)) ValueCell.updateIfChanged(values[k], update[k]);
  }

  function dispatchThreads(kernel: ComputeKernel, threads: number) {
    const { x, y } = getDispatchSize(Math.ceil(threads / ThreadWorkgroupSize), MaxWorkgroups);
    kernel.dispatch(x, y);
  }

  /**
   * The centres' buffers, the centres binned by cell of their segments' grids (the counts one past the last cell: their
   * prefix sum ends each cell's centres), the kernels bound to them
   */
  function prepareCentres(
    segmentValues: { uSegmentCount: number; segments: StorageBuffer },
    maxGroupCount: number,
    cellCount: number,
    means: StorageBuffer,
    binSegments: StorageBuffer,
    groupCount: StorageBuffer,
  ) {
    const centreCell = buffer('centre cell', maxGroupCount * 4);
    const centreRank = buffer('centre rank', maxGroupCount * 4);
    const centreSorted = buffer('centre sorted', maxGroupCount * 4);
    const centreCounts = buffer('centre counts', (cellCount + 1) * 4);
    const centreStarts = buffer('centre starts', (cellCount + 1) * 4);
    set(centreBinValues, {
      ...segmentValues,
      uCount: maxGroupCount,
      means,
      binSegments,
      binCount: groupCount,
      centreCell,
      centreRank,
      centreCounts,
    });
    set(centreScatterValues, {
      uCount: maxGroupCount,
      atomCell: centreCell,
      atomRank: centreRank,
      cellStarts: centreStarts,
      sorted: centreSorted,
    });
    return { centreStarts, centreSorted, centreCounts };
  }

  /** The centres binned (`prepareCentres`' kernels; their counts cleared before the pass), in the open pass */
  function binCentresOf(centreCounts: StorageBuffer, centreStarts: StorageBuffer, cellCount: number, groups: number) {
    dispatchThreads(centreBin, groups);
    prefixSum.run(centreCounts, centreStarts, cellCount + 1);
    dispatchThreads(centreScatter, groups);
  }

  /**
   * e-means epochs from the seeds (`eMeans3D` as the blob grouping runs it): per epoch the atoms' batches (a hash, as
   * the CPU's), each batch's assignment and the clusters' running averages updated by its atoms
   */
  function runEMeans(
    atoms: StorageBuffer,
    atomCount: number,
    maxGroupCount: number,
    epochs: number,
    segmentValues: { uSegmentCount: number; segments: StorageBuffer },
    b: {
      assignment: StorageBuffer;
      atomCell: StorageBuffer;
      atomRank: StorageBuffer;
      sorted: StorageBuffer;
      groups: StorageBuffer;
      means: StorageBuffer;
      groupCount: StorageBuffer;
      args: StorageBuffer;
      centreStarts: StorageBuffer;
      centreSorted: StorageBuffer;
      centreCounts: StorageBuffer;
      clusterCounts: StorageBuffer;
      clusterStarts: StorageBuffer;
      cellCount: number;
      binCentres: () => void;
    },
  ) {
    const batches = BlobEMeansBatches;
    const { alpha0, seed } = DefaultEMeans3DOptions;
    // the counts one past the last batch: their prefix sum ends the last batch
    const batchCounts = buffer('batch counts', (batches + 1) * 4);
    const batchStarts = buffer('batch starts', (batches + 1) * 4);
    const batchOrder = buffer('batch order', atomCount * 4);
    const batchArgsBuffer = buffer('batch args', batches * 12);
    const weights = buffer('weights', maxGroupCount * 4);
    const batchValues = { batchStarts, batchOrder };
    set(batchKeyValues, {
      ...segmentValues,
      uCount: atomCount,
      uBatches: batches,
      assignment: b.assignment,
      atomCell: b.atomCell,
      atomRank: b.atomRank,
      batchCounts,
    });
    set(batchScatterOrderValues, {
      uCount: atomCount,
      atomCell: b.atomCell,
      atomRank: b.atomRank,
      cellStarts: batchStarts,
      sorted: batchOrder,
    });
    set(batchArgsValues, { uBatches: batches, batchStarts, batchArgs: batchArgsBuffer });
    set(batchAssignValues, {
      ...segmentValues,
      ...batchValues,
      atoms,
      means: b.means,
      centreStarts: b.centreStarts,
      centreSorted: b.centreSorted,
      assignment: b.assignment,
    });
    set(batchCountValues, {
      ...batchValues,
      assignment: b.assignment,
      atomRank: b.atomRank,
      clusterCounts: b.clusterCounts,
    });
    set(batchScatterValues, {
      ...batchValues,
      assignment: b.assignment,
      atomRank: b.atomRank,
      clusterStarts: b.clusterStarts,
      sorted: b.sorted,
    });
    set(batchUpdateValues, {
      atoms,
      bins: b.groups,
      binCount: b.groupCount,
      sorted: b.sorted,
      means: b.means,
      weights,
    });

    // a count of 0: the first batch with atoms of a cluster replaces its seed (the CPU's 1e-10)
    weights.clear(0, maxGroupCount * 4);
    const total = epochs * batches;
    for (let epoch = 0, step = 0; epoch < epochs; ++epoch) {
      batchCounts.clear(0, (batches + 1) * 4);
      compute.beginComputePass({ label: 'blob e-means batches' });
      // the key's bits as an i32 uniform, read back as u32
      set(batchKeyValues, { uEpochKey: eMeansEpochKey(seed, epoch) | 0 });
      dispatchThreads(batchKey, atomCount);
      prefixSum.run(batchCounts, batchStarts, batches + 1);
      dispatchThreads(batchScatterOrder, atomCount);
      batchArgs.dispatch(1);
      compute.endComputePass();

      for (let batch = 0; batch < batches; ++batch, ++step) {
        b.centreCounts.clear(0, (b.cellCount + 1) * 4);
        b.clusterCounts.clear(0, maxGroupCount * 4);
        compute.beginComputePass({ label: 'blob e-means batch' });
        b.binCentres();
        for (const v of [batchAssignValues, batchCountValues, batchScatterValues]) set(v, { uBatch: batch });
        batchAssign.dispatchIndirect(batchArgsBuffer, batch * 12);
        batchCount.dispatchIndirect(batchArgsBuffer, batch * 12);
        prefixSum.run(b.clusterCounts, b.clusterStarts, maxGroupCount);
        batchScatter.dispatchIndirect(batchArgsBuffer, batch * 12);
        dispatchThreads(ranges, maxGroupCount);
        set(batchUpdateValues, { uAlpha: eMeansStep(alpha0, step, total) });
        batchUpdate.dispatchIndirect(b.args, 0);
        compute.endComputePass();
      }
    }
  }

  return {
    run: (atoms, segmentList, blobSize, iterations = 0, method = 'clustering') => {
      const segments = segmentList.filter((s) => s.atomCount > 0);
      if (segments.length === 0 || !(blobSize > 0)) return undefined;
      const { records, cellCount } = getBlobGridSegmentRecords(segments, blobSize);
      const last = segments[segments.length - 1];
      const atomCount = last.atomStart + last.atomCount;
      const maxGroupCount = Math.min(
        cellCount,
        segments.reduce((n, s) => n + s.atomCount, 0),
      );
      // its buffers within a storage buffer (the fits' of their shape checked by the caller: `getBlobClusteringBytes`)
      if (getBlobClusteringBytes({ cells: cellCount, atoms: atomCount }) > compute.maxStorageBufferSize)
        return undefined;

      const segmentBuffer = buffer('segments', records.byteLength);
      segmentBuffer.write(records);
      const atomCell = buffer('atom cell', atomCount * 4);
      const atomRank = buffer('atom rank', atomCount * 4);
      const sorted = buffer('sorted', atomCount * 4);
      const assignment = buffer('assignment', atomCount * 4);
      const cellCounts = buffer('cell counts', cellCount * 4);
      const cellStarts = buffer('cell starts', cellCount * 4);
      const occupiedMarks = buffer('occupied', cellCount * 4);
      const binIndex = buffer('bin index', cellCount * 4);
      const groups = buffer('groups', maxGroupCount * 8);
      const binSegments = buffer('bin segments', maxGroupCount * 4);
      const means = buffer('means', maxGroupCount * 16);
      const groupCount = buffer('group count', 4);
      const argsBuffer = buffer('args', 12);
      const segmentValues = { uSegmentCount: segments.length, segments: segmentBuffer };

      set(binValues, { ...segmentValues, uCount: atomCount, atoms, atomCell, atomRank, cellCounts, assignment });
      set(scatterValues, { uCount: atomCount, atomCell, atomRank, cellStarts, sorted });
      set(occupiedValues, { uCellCount: cellCount, cellCounts, occupied: occupiedMarks });
      set(binsValues, {
        ...segmentValues,
        uCellCount: cellCount,
        cellCounts,
        cellStarts,
        binIndex,
        bins: groups,
        binSegments,
      });
      set(argsValues, { binCount: groupCount, args: argsBuffer });
      set(seedsValues, { atoms, bins: groups, binCount: groupCount, sorted, means, assignment });

      cellCounts.clear(0, cellCount * 4);
      compute.beginComputePass({ label: 'blob grid seeds' });
      dispatchThreads(bin, atomCount);
      prefixSum.run(cellCounts, cellStarts, cellCount);
      dispatchThreads(scatter, atomCount);
      dispatchThreads(occupied, cellCount);
      // the total is in the prefix sum's own buffer, read before its next run
      set(argsValues, { binTotal: prefixSum.run(occupiedMarks, binIndex, cellCount) });
      args.dispatch(1);
      dispatchThreads(bins, cellCount);
      seeds.dispatchIndirect(argsBuffer, 0);
      compute.endComputePass();

      if (iterations > 0) {
        const { centreStarts, centreSorted, centreCounts } = prepareCentres(
          segmentValues,
          maxGroupCount,
          cellCount,
          means,
          binSegments,
          groupCount,
        );
        const clusterCounts = buffer('cluster counts', maxGroupCount * 4);
        const clusterStarts = buffer('cluster starts', maxGroupCount * 4);
        set(assignValues, {
          ...segmentValues,
          uCount: atomCount,
          atoms,
          means,
          centreStarts,
          centreSorted,
          assignment,
        });
        set(countValues, { uCount: atomCount, assignment, atomRank, clusterCounts });
        set(clusterScatterValues, {
          uCount: atomCount,
          atomCell: assignment,
          atomRank,
          cellStarts: clusterStarts,
          sorted,
        });
        set(rangesValues, { uCount: maxGroupCount, binCount: groupCount, clusterStarts, clusterCounts, bins: groups });

        const binCentres = () => binCentresOf(centreCounts, centreStarts, cellCount, maxGroupCount);
        // the atoms grouped by their clusters: each cluster's range of sorted atoms, its mean
        const groupClusters = () => {
          dispatchThreads(count, atomCount);
          prefixSum.run(clusterCounts, clusterStarts, maxGroupCount);
          dispatchThreads(clusterScatter, atomCount);
          dispatchThreads(ranges, maxGroupCount);
          seeds.dispatchIndirect(argsBuffer, 0);
        };

        if (method === 'emeans') {
          runEMeans(atoms, atomCount, maxGroupCount, iterations, segmentValues, {
            assignment,
            atomCell,
            atomRank,
            sorted,
            groups,
            means,
            groupCount,
            args: argsBuffer,
            centreStarts,
            centreSorted,
            centreCounts,
            clusterCounts,
            clusterStarts,
            cellCount,
            binCentres,
          });
          clusterCounts.clear(0, maxGroupCount * 4);
          compute.beginComputePass({ label: 'blob e-means groups' });
          groupClusters();
          compute.endComputePass();
        } else {
          for (let i = 0; i < iterations; ++i) {
            centreCounts.clear(0, (cellCount + 1) * 4);
            clusterCounts.clear(0, maxGroupCount * 4);
            compute.beginComputePass({ label: 'blob lloyd pass' });
            binCentres();
            dispatchThreads(assign, atomCount);
            groupClusters();
            compute.endComputePass();
          }
        }
      }
      const result = { sorted, groups, means, groupCount, assignment, maxGroupCount };
      lastRun = { result, atoms, args: argsBuffer, segments, segmentBuffer, binSegments, cellCount };
      lastFit = undefined;
      return result;
    },
    fit: (radiusOffset, sh) => {
      if (!lastRun) throw new Error('blob fit before a clustering run');
      const maxDegree = getBlobShMaxDegree(compute);
      if (sh && !(sh.degree >= 0 && sh.degree <= maxDegree && sh.regularization > 0)) {
        throw new Error(`a spherical-harmonics fit of degree 0 to ${maxDegree}, regularized`);
      }
      const { result, atoms, args } = lastRun;
      const vec4s = getBlobVec4s(sh?.degree);
      const blobs = buffer('blobs', result.maxGroupCount * vec4s * 16);
      const blobAtoms = buffer('blob atoms', result.maxGroupCount * 4);
      const groups = {
        uRadiusOffset: radiusOffset,
        atoms,
        bins: result.groups,
        binCount: result.groupCount,
        sorted: result.sorted,
        means: result.means,
        blobs,
        blobAtoms,
      };
      compute.beginComputePass({ label: 'blob fits' });
      if (sh) {
        const fitSh = getFitShKernel(getBlobShKernels(sh.degree).fit);
        set(fitSh.values, { ...groups, uDegree: sh.degree, uRegularization: sh.regularization, uBlobVec4s: vec4s });
        fitSh.kernel.dispatchIndirect(args, 0);
      } else {
        set(fitValues, groups);
        fitKernel.dispatchIndirect(args, 0);
      }
      compute.endComputePass();
      lastFit = { blobs, blobAtoms, vec4s, degree: sh ? sh.degree : -1 };
      return lastFit;
    },
    field: (layout, resolution, smoothness, atomGroups) => {
      if (!lastRun || !lastFit) throw new Error('blob field before a clustering run and its fit');
      const { result, segments, segmentBuffer, binSegments, cellCount } = lastRun;
      const { blobs, blobAtoms, vec4s, degree } = lastFit;
      const { brickDim, capacity } = layout;
      if (layout.segments.length !== segments.length) throw new Error('a blob field grid a segment of the run');
      const cells = capacity * IsosurfaceBrickSize ** 3;
      // the values, then the groups
      if (cells * 8 > compute.maxStorageBufferSize) return undefined;
      const brickCount = brickDim[0] * brickDim[1] * brickDim[2];
      if ((brickCount + 1) * 4 > compute.maxStorageBufferSize) return undefined;
      const { maxGroupCount, groupCount, means } = result;
      const segmentCount = segments.length;

      // the largest pad (words 8..11) by `blob-field-records`
      const fieldWords = new Uint32Array(segmentCount * 12);
      const fieldFloats = new Float32Array(fieldWords.buffer);
      layout.segments.forEach((f, k) => {
        fieldFloats.set(f.min, k * 12);
        fieldWords[k * 12 + 3] = f.originZ * IsosurfaceBrickSize;
        fieldWords.set(f.dim, k * 12 + 4);
        fieldWords[k * 12 + 7] = segments[k].atomStart;
      });
      // the commands of an earlier field submitted: its buffers are written ahead of commands not yet submitted
      compute.submit();
      const fieldSegments = buffer('field segments', fieldWords.byteLength);
      fieldSegments.write(fieldWords);
      // the bricks' buffers scratch (`getScratchBuffer`): a large grid's (up to a storage buffer) not held once idle.
      // A last 0: the starts end with the total
      const flags = getScratchBuffer(compute, 'blob field flags', (brickCount + 1) * 4);
      const starts = getScratchBuffer(compute, 'blob field starts', (brickCount + 1) * 4);
      // the counts, the table, the kept slots' bricks, then per segment its first kept slot and its kept bricks
      const metaSegments = 2 + brickCount + capacity;
      const meta = getScratchBuffer(compute, 'blob field meta', (metaSegments + 2 * segmentCount) * 4);
      const data = getScratchBuffer(compute, 'blob field data', cells * 8);
      const args = buffer('field dispatch', 12);
      const table = buffer('field segment table', segmentCount * MolecularSurfaceSegmentRecordBytes);
      const segmentArgs = buffer('field segment dispatch', segmentCount * 12);
      const records = buffer('field records', segmentCount * MolecularSurfaceSegmentRecordBytes);
      // `ses-brick-segments`' check words: none here (the molecular surface's counters and neighbour total)
      const noCheck = buffer('field no check', 24);
      const blobGroups = buffer('field blob groups', maxGroupCount * 4);
      const { centreStarts, centreSorted, centreCounts } = prepareCentres(
        { uSegmentCount: segmentCount, segments: segmentBuffer },
        maxGroupCount,
        cellCount,
        means,
        binSegments,
        groupCount,
      );

      flags.clear(0, (brickCount + 1) * 4);
      noCheck.clear(0, 24);
      records.clear(0, segmentCount * MolecularSurfaceSegmentRecordBytes);
      centreCounts.clear(0, (cellCount + 1) * 4);

      const cellOf = (v: number | StorageBuffer | Vec3) => ValueCell.create(v) as ValueCell<any>;
      const fieldValues = { uResolution: cellOf(resolution), fieldSegments: cellOf(fieldSegments) };
      compute.beginComputePass({ label: 'blob field' });
      dispatchThreads(
        keptKernel(BlobFieldMarkKernel, BlobFieldMarkSchema, {
          ...fieldValues,
          uCount: cellOf(maxGroupCount),
          uBlobVec4s: cellOf(vec4s),
          uBrickDim: cellOf(brickDim),
          binCount: cellOf(groupCount),
          binSegments: cellOf(binSegments),
          blobs: cellOf(blobs),
          blobAtoms: cellOf(blobAtoms),
          fieldRecords: cellOf(records),
          brickFlags: cellOf(flags),
        }),
        maxGroupCount,
      );
      dispatchThreads(
        keptKernel(BlobFieldGroupsKernel, BlobFieldGroupsSchema, {
          ...fieldValues,
          uCount: cellOf(maxGroupCount),
          uMapped: cellOf(atomGroups ? 1 : 0),
          binCount: cellOf(groupCount),
          binSegments: cellOf(binSegments),
          blobAtoms: cellOf(blobAtoms),
          atomGroups: cellOf(atomGroups ?? placeholder),
          blobGroups: cellOf(blobGroups),
        }),
        maxGroupCount,
      );
      prefixSum.run(flags, starts, brickCount + 1);
      // each segment its own slots: one short of them takes none of the others'
      const slotValues = writeSegmentSlots(compute, keptKernel, prefixSum, 'blob field', {
        ranges: layout.segments.map((f, k) => ({
          brickStart: f.originZ * brickDim[0] * brickDim[1],
          brickEnd: (k + 1 < segmentCount ? layout.segments[k + 1].originZ : brickDim[2]) * brickDim[0] * brickDim[1],
        })),
        capacities: layout.segments.map((f) => f.capacity),
        capacity,
        brickCount,
        metaSegments,
        flags,
        starts,
        meta,
        args,
      });
      dispatchThreads(
        keptKernel(SesBrickSegmentsKernel, SesBrickSegmentsSchema, {
          ...slotValues,
          uAtoms: cellOf(0),
          brickStarts: cellOf(starts),
          brickMeta: cellOf(meta),
          counters: cellOf(noCheck),
          nbOffsets: cellOf(noCheck),
          segments: cellOf(table),
          segmentArgs: cellOf(segmentArgs),
        }),
        segmentCount,
      );
      dispatchThreads(
        keptKernel(BlobFieldRecordsKernel, BlobFieldRecordsSchema, {
          uSegmentCount: cellOf(segmentCount),
          segmentTable: cellOf(table),
          fieldRecords: cellOf(records),
          fieldSegments: cellOf(fieldSegments),
        }),
        segmentCount,
      );
      binCentresOf(centreCounts, centreStarts, cellCount, maxGroupCount);
      keptKernel(getBlobShKernels(degree).fill, BlobFieldFillSchema, {
        ...fieldValues,
        uSegmentCount: cellOf(segmentCount),
        segments: cellOf(segmentBuffer),
        uAlpha: cellOf(smoothness),
        uDegree: cellOf(degree),
        uBlobVec4s: cellOf(vec4s),
        uCells: cellOf(cells),
        uMetaSlots: cellOf(2 + brickCount),
        uBrickDim: cellOf(brickDim),
        brickMeta: cellOf(meta),
        centreStarts: cellOf(centreStarts),
        centreSorted: cellOf(centreSorted),
        blobs: cellOf(blobs),
        blobGroups: cellOf(blobGroups),
        data: cellOf(data),
      }).dispatchIndirect(args, 0);
      compute.endComputePass();
      return { brickDim, capacity, meta, data, args, segments: { table, args: segmentArgs, metaSegments }, records };
    },
    releaseBuffers: () => {
      for (const b of buffers.values()) b.destroy();
      buffers.clear();
      lastRun = undefined;
      lastFit = undefined;
    },
    destroy: () => {
      for (const k of kernels) k.destroy();
      for (const k of fitShKernels.values()) k.kernel.destroy();
      fitShKernels.clear();
      fieldKernels.destroy();
      prefixSum.destroy();
      for (const b of buffers.values()) b.destroy();
      buffers.clear();
      placeholder.destroy();
    },
  };
}
