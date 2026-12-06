/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Vec2, Vec3 } from '@molstar/core/math/linear-algebra';
import {
  type ComputeContext,
  KernelCode,
  type KernelRequest,
  type StorageBuffer,
  StorageBufferSpec,
  StorageTextureSpec,
} from '../compute.js';
import type { GraphicsContext } from '../context.js';
import { DefineSpec, UniformSpec } from '../renderable/schema.js';
import type { Texture } from '../texture.js';
import type { DataArray } from '../renderable/util.js';
import { SegmentedArray } from '../segmented-array.js';
import { getDispatchSize } from './prefix-sum.js';
import { getKeptKernel, type KeptKernelValues } from './kept-kernel.js';
import { getScratchBuffer } from './scratch.js';

/**
 * Color smoothing with compute kernels: the colors of sampled vertices accumulated into the cells of a grid, weighted
 * by distance (fixed-point atomic sums), then normalized into the 2d atlas of the grid: a texture
 * (`color-smoothing-normalize`), or a range of a storage buffer (`color-smoothing-normalize-buffer`, a word a texel:
 * sampled per vertex right after, `computeLayerSampling`). The colors from a storage buffer (`writeSmoothingColors`).
 * The vertices of texture meshes in the vertex arena, read through the page table (`color-smoothing-accumulate`, see
 * `extractArenaIsosurface`), as the point sprite accumulation on WebGL; or of a mesh in storage buffers
 * (`color-smoothing-accumulate-mesh`, `GpuMeshVertices`), as the CPU's splat (`calcMeshColorSmoothing`). The sums span
 * a region of the grid (the reached instances' cells; all of it by default), in slabs of slices where they exceed the
 * storage buffer limit; the atlas outside the region zero.
 */

export const ColorAccumulateKernel = KernelCode('color-smoothing-accumulate', [64]);
export const ColorAccumulateMeshKernel = KernelCode('color-smoothing-accumulate-mesh', [64]);
export const ColorNormalizeKernel = KernelCode('color-smoothing-normalize', [8, 8]);
export const ColorNormalizeBufferKernel = KernelCode('color-smoothing-normalize-buffer', [8, 8]);

const AccumulateUniforms = {
  uSampleCount: UniformSpec('i'),
  uInstanceCount: UniformSpec('i'),
  uStride: UniformSpec('i'),
  uGroupCount: UniformSpec('i'),
  uGridDim: UniformSpec('iv3'),
  /** first slice and slice count of the slab, within the region */
  uSlab: UniformSpec('iv2'),
  /** the region of the grid the sums span: its first cell and the cell past its last */
  uRegionMin: UniformSpec('iv3'),
  uRegionMax: UniformSpec('iv3'),
  /** the grid's minimum */
  uBboxMin: UniformSpec('v3'),
  uResolution: UniformSpec('f'),
  /** the first of the splat's transforms in `transforms` and of its rows in `instances` (`writeTransient`) */
  uTransformOffset: UniformSpec('i'),
  uRowOffset: UniformSpec('i'),
  /** the first word of the colors in `colors`, and their bytes an element (`rgba8` 4, `r8` 1) */
  uColorOffset: UniformSpec('i'),
  uColorItemSize: UniformSpec('i'),
  dColorType: DefineSpec('string', ['group', 'groupInstance']),
};

export const ColorAccumulateSchema = {
  ...AccumulateUniforms,
  /** an upper bound of the vertex count, the drawn count is in the page table */
  uVertexCount: UniformSpec('i'),
  /** the grid's size, for the point sprite's cells */
  uBboxSize: UniformSpec('v3'),
  isoTable: StorageBufferSpec('u32', 'read'),
  /** the surface's table's first word in `isoTable` */
  uIsoTableBase: UniformSpec('i'),
  isoVertices: StorageBufferSpec('u32', 'read'),
  /** the arena's triangles (the surface's range from the table) */
  isoTriangles: StorageBufferSpec('u32', 'read'),
  transforms: StorageBufferSpec('mat4x4<f32>', 'read'),
  instances: StorageBufferSpec('u32', 'read'),
  colors: StorageBufferSpec('u32', 'read'),
  sums: StorageBufferSpec('atomic<u32>', 'read-write'),
};

export const ColorAccumulateMeshSchema = {
  ...AccumulateUniforms,
  uVertexCount: UniformSpec('i'),
  /** the mesh's first vertex in `positions` and `vertexGroups` */
  uVertexOffset: UniformSpec('i'),
  /** xyz per vertex */
  positions: StorageBufferSpec('f32', 'read'),
  /** the group per vertex */
  vertexGroups: StorageBufferSpec('u32', 'read'),
  transforms: StorageBufferSpec('mat4x4<f32>', 'read'),
  instances: StorageBufferSpec('u32', 'read'),
  colors: StorageBufferSpec('u32', 'read'),
  sums: StorageBufferSpec('atomic<u32>', 'read-write'),
};

export const ColorNormalizeSchema = {
  uGridDim: UniformSpec('iv3'),
  uSlab: UniformSpec('iv2'),
  uRegionMin: UniformSpec('iv3'),
  uRegionMax: UniformSpec('iv3'),
  uTexCols: UniformSpec('i'),
  sums: StorageBufferSpec('u32', 'read'),
  outColor: StorageTextureSpec('rgba', 'ubyte', '2d', 'write'),
};

export const ColorNormalizeBufferSchema = {
  uGridDim: UniformSpec('iv3'),
  uSlab: UniformSpec('iv2'),
  uRegionMin: UniformSpec('iv3'),
  uRegionMax: UniformSpec('iv3'),
  uTexCols: UniformSpec('i'),
  /** the atlas's size, and its first word in `outGrid` */
  uGridTexDim: UniformSpec('iv2'),
  uGridOffset: UniformSpec('i'),
  sums: StorageBufferSpec('u32', 'read'),
  outGrid: StorageBufferSpec('u32', 'read-write'),
};

// the same requests every call: a request's pipeline key is kept by the request (`ComputeContext.prepareKernels`),
// asked for by every unit's surface
const ColorNormalizeRequest: KernelRequest = { code: ColorNormalizeKernel, schema: ColorNormalizeSchema };
const ColorNormalizeBufferRequest: KernelRequest = {
  code: ColorNormalizeBufferKernel,
  schema: ColorNormalizeBufferSchema,
};
const ColorSmoothingRequests = {
  group: [
    { code: ColorAccumulateKernel, schema: ColorAccumulateSchema, defines: { dColorType: 'group' } },
    ColorNormalizeRequest,
    ColorNormalizeBufferRequest,
  ],
  groupInstance: [
    { code: ColorAccumulateKernel, schema: ColorAccumulateSchema, defines: { dColorType: 'groupInstance' } },
    ColorNormalizeRequest,
    ColorNormalizeBufferRequest,
  ],
} satisfies Record<string, readonly KernelRequest[]>;
const MeshColorSmoothingRequests = {
  group: [
    { code: ColorAccumulateMeshKernel, schema: ColorAccumulateMeshSchema, defines: { dColorType: 'group' } },
    ColorNormalizeRequest,
    ColorNormalizeBufferRequest,
  ],
  groupInstance: [
    { code: ColorAccumulateMeshKernel, schema: ColorAccumulateMeshSchema, defines: { dColorType: 'groupInstance' } },
    ColorNormalizeRequest,
    ColorNormalizeBufferRequest,
  ],
} satisfies Record<string, readonly KernelRequest[]>;

/** The kernels of `computeColorSmoothing` for `colorType`, see `ComputeContext.prepareKernels` */
export function getColorSmoothingKernels(colorType: 'group' | 'groupInstance'): readonly KernelRequest[] {
  return ColorSmoothingRequests[colorType];
}

/** The kernels of `computeColorSmoothing` of both color types */
export const ColorSmoothingKernels: readonly KernelRequest[] = [
  ...ColorSmoothingRequests.group,
  ...ColorSmoothingRequests.groupInstance,
];

/** The kernels of `computeMeshColorSmoothing` for `colorType`, see `ComputeContext.prepareKernels` */
export function getMeshColorSmoothingKernels(colorType: 'group' | 'groupInstance'): readonly KernelRequest[] {
  return MeshColorSmoothingRequests[colorType];
}

/** Per grid cell: weighted rgba and the weight */
const SumsPerCell = 5;

/** Per-dimension dispatch limit of the WebGPU core */
const MaxWorkgroups = 65535;

export function isComputeColorSmoothingSupported(
  graphics: GraphicsContext,
): graphics is GraphicsContext & { compute: ComputeContext } {
  const { compute } = graphics;
  return (
    !!compute &&
    compute.isKernelSupported(ColorAccumulateKernel) &&
    compute.isKernelSupported(ColorNormalizeKernel) &&
    compute.isKernelSupported(ColorNormalizeBufferKernel)
  );
}

export function isComputeMeshColorSmoothingSupported(
  graphics: GraphicsContext,
): graphics is GraphicsContext & { compute: ComputeContext } {
  const { compute } = graphics;
  return (
    !!compute &&
    compute.isKernelSupported(ColorAccumulateMeshKernel, ColorAccumulateMeshSchema) &&
    compute.isKernelSupported(ColorNormalizeKernel) &&
    compute.isKernelSupported(ColorNormalizeBufferKernel)
  );
}

interface SampledInstances {
  /** every `stride`-th vertex is sampled */
  stride: number;
  /** the samples, `round(vertexCount / stride)` when not given (the CPU's: `ceil`) */
  sampleCount?: number;
  /** the instances splatted, their transforms and rows (`instanceBuffer`, of the colors) */
  instanceCount: number;
  groupCount: number;
  transformBuffer: Float32Array;
  instanceBuffer: Uint32Array;
  colorData: SmoothingColors;
  colorType: 'group' | 'groupInstance';
}

/** The colors (or a layer) a splat reads (`writeSmoothingColors`): by group, and by instance for `groupInstance` */
export interface SmoothingColors {
  readonly buffer: StorageBuffer;
  /** in words */
  readonly offset: number;
  /** `rgba8` 4, `r8` 1 (four a word, low byte first) */
  readonly itemSize: 1 | 4;
}

/**
 * The elements of `data` (`itemSize` bytes each) written for the splats recorded in this submission
 * (`ComputeContext.writeTransient`: the buffers of a submission's writes, no buffer or texture a splat)
 */
export function writeSmoothingColors(
  compute: ComputeContext,
  data: DataArray<Uint8Array>,
  itemSize: 1 | 4,
): SmoothingColors {
  const source = data.array as Uint8Array | SegmentedArray;
  const bytes = Math.min(source.length, data.count * itemSize);
  const words = Math.max(1, Math.ceil(bytes / 4));
  let array = SegmentedArray.is(source)
    ? (SegmentedArray.read(source, 0, bytes) as Uint8Array)
    : (source as Uint8Array).subarray(0, bytes);
  if (bytes !== words * 4 || array.byteOffset % 4 !== 0) {
    const padded = new Uint8Array(words * 4);
    padded.set(array);
    array = padded;
  }
  const range = compute.writeTransient(array);
  return { buffer: range.buffer, offset: range.byteOffset / 4, itemSize };
}

/** Whether a grid's atlas of `width` × `height` words fits a storage buffer (`getSmoothingGridScratch`) */
export function fitsSmoothingGridScratch(compute: ComputeContext, width: number, height: number) {
  return width * height * 4 <= compute.maxStorageBufferSize;
}

/**
 * A range of `width` × `height` words for a grid's atlas (`color-smoothing-normalize-buffer`): the context's scratch,
 * kept and grown (`getScratchBuffer`); its commands in the order recorded, so a grid is read by the sampling recorded
 * right after it and then overwritten by the next (no buffer or texture a grid)
 */
export function getSmoothingGridScratch(compute: ComputeContext, width: number, height: number): SmoothingGridRange {
  return { buffer: getScratchBuffer(compute, 'color smoothing grid', Math.max(4, width * height * 4)), offset: 0 };
}

/**
 * A grid's atlas in a storage buffer (`color-smoothing-normalize-buffer`, read by `computeLayerSampling`): a word a
 * texel from word `offset` of `buffer`
 */
export interface SmoothingGridRange {
  readonly buffer: StorageBuffer;
  readonly offset: number;
}

export interface ColorSmoothingSamples extends SampledInstances {
  /** an upper bound, the drawn count is in the page table */
  vertexCount: number;
  /** the page table, positions and triangles of the surface in the vertex arena */
  arena: { table: StorageBuffer; tableBase: number; vertices: StorageBuffer; triangles: StorageBuffer };
}

export interface MeshColorSmoothingSamples extends SampledInstances {
  vertexCount: number;
  /** xyz per vertex and the group per vertex (`GpuMeshVertices`), the mesh's from `vertexOffset` */
  positions: StorageBuffer;
  groups: StorageBuffer;
  vertexOffset: number;
}

export interface ColorSmoothingGrid {
  gridDim: Vec3;
  /** slices per row of the atlas */
  texCols: number;
  /** size of the atlas, `texCols` × `gridDim[0]` wide */
  width: number;
  height: number;
  bboxMin: Vec3;
  bboxSize: Vec3;
  resolution: number;
  /**
   * the cells the sums span (min x, y, z, exclusive max x, y, z; `getSplatInstances`' region): the atlas zero outside
   * it; all of the grid when not given
   */
  region?: ArrayLike<number>;
}

/**
 * Writes the smoothed colors of `samples` (texture meshes) on `grid` into `out`: the rgba texture (defined to the atlas
 * size), or a range of a storage buffer
 */
export function computeColorSmoothing(
  compute: ComputeContext,
  samples: ColorSmoothingSamples,
  grid: ColorSmoothingGrid,
  out: Texture | SmoothingGridRange,
) {
  smooth(compute, samples, grid, out, (uniforms, buffers) =>
    getKeptKernel(compute, ColorAccumulateKernel, ColorAccumulateSchema, samples.colorType, {
      ...uniforms,
      ...buffers,
      uVertexCount: samples.vertexCount,
      uBboxSize: grid.bboxSize,
      isoTable: samples.arena.table,
      uIsoTableBase: samples.arena.tableBase,
      isoVertices: samples.arena.vertices,
      isoTriangles: samples.arena.triangles,
    }),
  );
}

/** Writes the smoothed colors of `samples` (a mesh's) on `grid` into `out`, as `computeColorSmoothing` */
export function computeMeshColorSmoothing(
  compute: ComputeContext,
  samples: MeshColorSmoothingSamples,
  grid: ColorSmoothingGrid,
  out: Texture | SmoothingGridRange,
) {
  smooth(compute, samples, grid, out, (uniforms, buffers) =>
    getKeptKernel(compute, ColorAccumulateMeshKernel, ColorAccumulateMeshSchema, samples.colorType, {
      ...uniforms,
      ...buffers,
      uVertexCount: samples.vertexCount,
      uVertexOffset: samples.vertexOffset,
      positions: samples.positions,
      vertexGroups: samples.groups,
    }),
  );
}

type AccumulateValues = Omit<KeptKernelValues<typeof AccumulateUniforms>, 'dColorType'> & {
  dColorType: 'group' | 'groupInstance';
};

/** The sums kept by a context (`getSums`): those of larger grids made and destroyed by their splat */
const SumsKeptBytes = 16 * 1024 * 1024;

/**
 * A buffer of at least `byteLength` for a splat's sums, zeroed by the splat: the context's scratch up to
 * `SumsKeptBytes` (`getScratchBuffer`: grown, released once idle or by `releaseScratchBuffers`), `own` (destroyed by
 * the splat) beyond. Shared by the splats of a submission: their clears, accumulations and normalizations run in the
 * order recorded
 */
function getSums(compute: ComputeContext, byteLength: number) {
  if (byteLength > SumsKeptBytes) return { sums: compute.createBuffer(byteLength, 'color smoothing sums'), own: true };
  const kept = Math.max(byteLength, Math.min(SumsKeptBytes, 1024 * 1024));
  return { sums: getScratchBuffer(compute, 'color smoothing sums', kept), own: false };
}

function smooth(
  compute: ComputeContext,
  samples: SampledInstances & { vertexCount: number },
  grid: ColorSmoothingGrid,
  out: Texture | SmoothingGridRange,
  getAccumulate: (
    uniforms: AccumulateValues,
    buffers: { transforms: StorageBuffer; instances: StorageBuffer; colors: StorageBuffer; sums: StorageBuffer },
  ) => ReturnType<ComputeContext['createKernel']>,
) {
  const { gridDim, texCols, width, height } = grid;
  const range = 'buffer' in out ? out : undefined;
  if (!range) (out as Texture).define(width, height);
  const gridTexDim = Vec2.create(width, height);

  const region = grid.region ?? [0, 0, 0, gridDim[0], gridDim[1], gridDim[2]];
  const regionMin = Vec3.create(region[0], region[1], region[2]);
  const regionMax = Vec3.create(region[3], region[4], region[5]);
  const depth = regionMax[2] - regionMin[2];
  const sliceSize = (regionMax[0] - regionMin[0]) * (regionMax[1] - regionMin[1]) * SumsPerCell * 4;
  const slabDepth = Math.max(0, Math.min(depth, Math.floor(compute.maxStorageBufferSize / sliceSize)));
  if (depth > 0 && slabDepth < 1) throw new Error(`a color smoothing grid slice exceeds the storage buffer limit`);
  const sumsBytes = Math.max(4, slabDepth * sliceSize);
  const { sums, own } = getSums(compute, sumsBytes);
  // the inputs of this splat's dispatches, read at their offsets (by element)
  const transforms = compute.writeTransient(samples.transformBuffer);
  const instances = compute.writeTransient(samples.instanceBuffer);

  const sampleCount = samples.sampleCount ?? Math.round(samples.vertexCount / samples.stride);
  const { x, y } = getDispatchSize(Math.ceil((sampleCount * samples.instanceCount) / 64), MaxWorkgroups);
  // an empty region: one pass, the atlas zeroed (the first slab's, the region's start)
  const end = Math.max(regionMax[2], regionMin[2] + 1);
  for (let z = regionMin[2]; z < end; z += Math.max(1, slabDepth)) {
    // zeroed before each slab (a kept buffer holds the former splat's); the clear ends the open compute pass
    sums.clear(0, sumsBytes);
    const slab = Vec2.create(z, slabDepth);
    const accumulate = getAccumulate(
      {
        uSampleCount: sampleCount,
        uInstanceCount: samples.instanceCount,
        uStride: samples.stride,
        uGroupCount: samples.groupCount,
        uGridDim: gridDim,
        uSlab: slab,
        uRegionMin: regionMin,
        uRegionMax: regionMax,
        uBboxMin: grid.bboxMin,
        uResolution: grid.resolution,
        uTransformOffset: transforms.byteOffset / 64,
        uRowOffset: instances.byteOffset / 4,
        uColorOffset: samples.colorData.offset,
        uColorItemSize: samples.colorData.itemSize,
        dColorType: samples.colorType,
      },
      { transforms: transforms.buffer, instances: instances.buffer, colors: samples.colorData.buffer, sums },
    );
    compute.beginComputePass({ label: 'color smoothing' });
    if (slabDepth > 0) accumulate.dispatch(x, y);
    // after the accumulation's dispatch: a kept kernel's values are those of its last set
    const normalized = {
      uGridDim: gridDim,
      uSlab: slab,
      uRegionMin: regionMin,
      uRegionMax: regionMax,
      uTexCols: texCols,
    };
    const normalize = range
      ? getKeptKernel(compute, ColorNormalizeBufferKernel, ColorNormalizeBufferSchema, '', {
          ...normalized,
          uGridTexDim: gridTexDim,
          uGridOffset: range.offset,
          sums,
          outGrid: range.buffer,
        })
      : getKeptKernel(compute, ColorNormalizeKernel, ColorNormalizeSchema, '', {
          ...normalized,
          sums,
          outColor: out as Texture,
        });
    normalize.dispatch(Math.ceil(width / 8), Math.ceil(height / 8));
    compute.endComputePass();
  }
  if (own) sums.destroy();
}
