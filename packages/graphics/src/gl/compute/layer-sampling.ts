/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { Vec2, Vec3, Vec4 } from '@molstar/core/math/linear-algebra';
import {
  type ComputeContext,
  KernelCode,
  type KernelRequest,
  type StorageBuffer,
  StorageBufferSpec,
} from '../compute.js';
import type { GraphicsContext } from '../context.js';
import { DefineSpec, UniformSpec } from '../renderable/schema.js';
import {
  getMeshColorSmoothingKernels,
  isComputeMeshColorSmoothingSupported,
  type SmoothingGridRange,
} from './color-smoothing.js';
import { getDispatchSize } from './prefix-sum.js';
import { getKeptKernel } from './kept-kernel.js';

/**
 * A smoothed layer sampled per vertex and instance on the GPU (`vertexInstance` data of a mesh): its grid (the 2d atlas
 * of `calcMeshColorSmoothing`, a word a texel in a storage buffer) filtered linearly at each vertex of each instance,
 * as the mesh shaders sample a layer's grid, into a storage buffer of `rgba8` or `r8` elements (`DataLayers`)
 */

export const LayerSampleKernel = KernelCode('layer-sample-vertices', [64]);
/** Of a surface in a vertex arena: its vertices through its page table */
export const LayerSampleArenaKernel = KernelCode('layer-sample-arena-vertices', [64]);

const LayerSampleCommonSchema = {
  uVertexCount: UniformSpec('i'),
  uInstanceCount: UniformSpec('i'),
  /** the mesh's first instance in `transforms` */
  uInstanceOffset: UniformSpec('i'),
  /** the mesh's first instance in `reached` */
  uReachedOffset: UniformSpec('i'),
  /** the first element written in `outData` */
  uOutOffset: UniformSpec('i'),
  uGridDim: UniformSpec('v3'),
  uGridTexDim: UniformSpec('v2'),
  /** xyz: the grid's minimum, w: its scale (1 / resolution) */
  uGridTransform: UniformSpec('v4'),
  /** the grid's first word in `grid` */
  uGridOffset: UniformSpec('i'),
  /** the grid's atlas, a word (`rgba8`) a texel */
  grid: StorageBufferSpec('u32', 'read'),
  dItemSize: DefineSpec('string', ['1', '4']),
  transforms: StorageBufferSpec('mat4x4<f32>', 'read'),
  /** per instance: non-zero where the layer reaches it */
  reached: StorageBufferSpec('u32', 'read'),
  outData: StorageBufferSpec('u32', 'read-write'),
};

export const LayerSampleSchema = {
  ...LayerSampleCommonSchema,
  /** the mesh's first vertex in `positions` */
  uVertexOffset: UniformSpec('i'),
  /** xyz per vertex */
  positions: StorageBufferSpec('f32', 'read'),
};

export const LayerSampleArenaSchema = {
  ...LayerSampleCommonSchema,
  /** the surface's table's first word in `table` (`ArenaAllocation.tableBase`) */
  uTableBase: UniformSpec('i'),
  table: StorageBufferSpec('u32', 'read'),
  /** the arena's vertices (`VertexArena.vertices`) */
  vertices: StorageBufferSpec('u32', 'read'),
};

/** Per-dimension dispatch limit of the WebGPU core */
const MaxWorkgroups = 65535;

/** The kernels of `computeLayerSampling` for `itemSize`, see `ComputeContext.prepareKernels` */
export function getLayerSamplingKernels(itemSize: 1 | 4): KernelRequest[] {
  return [{ code: LayerSampleKernel, schema: LayerSampleSchema, defines: { dItemSize: `${itemSize}` } }];
}

/** The kernels of `computeLayerSampling` of arena surfaces for `itemSize` */
export function getArenaLayerSamplingKernels(itemSize: 1 | 4): KernelRequest[] {
  return [{ code: LayerSampleArenaKernel, schema: LayerSampleArenaSchema, defines: { dItemSize: `${itemSize}` } }];
}

/** The kernels of both item sizes */
export const LayerSamplingKernels: readonly KernelRequest[] = [
  ...getLayerSamplingKernels(1),
  ...getLayerSamplingKernels(4),
];

/** The kernels of arena surfaces of both item sizes */
export const ArenaLayerSamplingKernels: readonly KernelRequest[] = [
  ...getArenaLayerSamplingKernels(1),
  ...getArenaLayerSamplingKernels(4),
];

/** The splat's kernels of a CPU mesh's smoothed colors and layers on the GPU, of both color types */
export const MeshSmoothingKernels: readonly KernelRequest[] = [
  ...getMeshColorSmoothingKernels('group'),
  ...getMeshColorSmoothingKernels('groupInstance'),
];

/**
 * The splat's kernels of a smoothed layer (`groupInstance`: a layer's data by group and instance) alone: what a merged
 * surface splats on the GPU (its colors smoothed on the CPU, per vertex)
 */
export const MeshLayerSmoothingKernels: readonly KernelRequest[] = getMeshColorSmoothingKernels('groupInstance');

/**
 * Compiles the kernels of a smoothed layer on a CPU mesh in the background where they run and are not ready: the
 * sampling's (`computeLayerSampling`) and the splat's (`computeMeshColorSmoothing`); else the first smoothed layer
 * compiles them synchronously, blocking the queue; `arena`: also those of surfaces in the vertex arena (a merged
 * texture mesh's layers sampled through its page table). `undefined` where there is nothing to wait for
 */
export function prepareLayerSampling(graphics: GraphicsContext, arena = false): Promise<void> | undefined {
  const requests: KernelRequest[] = [];
  if (isComputeLayerSamplingSupported(graphics)) {
    if (!graphics.compute.hasKernels(LayerSamplingKernels)) requests.push(...LayerSamplingKernels);
    if (arena && !graphics.compute.hasKernels(ArenaLayerSamplingKernels)) requests.push(...ArenaLayerSamplingKernels);
  }
  if (isComputeMeshColorSmoothingSupported(graphics) && !graphics.compute.hasKernels(MeshLayerSmoothingKernels)) {
    requests.push(...MeshLayerSmoothingKernels);
  }
  if (requests.length === 0) return;
  return graphics.compute!.prepareKernels(requests);
}

export function isComputeLayerSamplingSupported(
  graphics: GraphicsContext,
): graphics is GraphicsContext & { compute: ComputeContext } {
  const { compute } = graphics;
  return !!compute && compute.isKernelSupported(LayerSampleKernel, LayerSampleSchema);
}

/** The vertices of a surface in a vertex arena, through its page table (`ArenaAllocation`) */
export interface LayerSamplingArenaVertices {
  readonly table: StorageBuffer;
  readonly tableBase: number;
  /** the arena's vertices (`VertexArena.vertices`), the buffer of now */
  readonly vertices: StorageBuffer;
}

export type LayerSamplingVertices =
  | {
      /** xyz per vertex, the mesh's from `vertexOffset` */
      positions: StorageBuffer;
      vertexOffset: number;
      arena?: undefined;
    }
  | {
      /**
       * an arena surface's: element `vertex` its vertex of that index in the surface (`iso_local_index_wgsl` of a
       * slot), `vertexCount` an upper bound (its reserved pages' vertices), those past its count zero
       */
      arena: LayerSamplingArenaVertices;
    };

export type LayerSamplingInput = LayerSamplingVertices & {
  vertexCount: number;
  instanceCount: number;
  /** a matrix per instance, the mesh's from `instanceOffset` */
  transforms: StorageBuffer;
  instanceOffset: number;
  /** a `u32` per instance of the mesh, non-zero where the layer reaches it */
  reached: StorageBuffer;
  /** the mesh's first instance in `reached` (0 where not given) */
  reachedOffset?: number;
  /** the grid (`calcMeshColorSmoothing`'s 2d atlas of slices), a word (`rgba8`) a texel */
  grid: SmoothingGridRange;
  gridDim: Vec3;
  gridTexDim: Vec2;
  gridTransform: Vec4;
  /** 4: `rgba8` (overpaint, substance), 1: `r8` (transparency, emissive) */
  itemSize: 1 | 4;
};

/** Writes the layer of `input` into `out` from element `outOffset`, in a compute pass of its own */
export function computeLayerSampling(
  compute: ComputeContext,
  input: LayerSamplingInput,
  out: StorageBuffer,
  outOffset: number,
) {
  const common = {
    uVertexCount: input.vertexCount,
    uInstanceCount: input.instanceCount,
    uInstanceOffset: input.instanceOffset,
    uReachedOffset: input.reachedOffset ?? 0,
    uOutOffset: outOffset,
    uGridDim: input.gridDim,
    uGridTexDim: input.gridTexDim,
    uGridTransform: input.gridTransform,
    uGridOffset: input.grid.offset,
    grid: input.grid.buffer,
    dItemSize: `${input.itemSize}` as const,
    transforms: input.transforms,
    reached: input.reached,
    outData: out,
  };
  // kept by the context (a sampling a surface, many a build): `getKeptKernel`
  const kernel = input.arena
    ? getKeptKernel(compute, LayerSampleArenaKernel, LayerSampleArenaSchema, common.dItemSize, {
        ...common,
        uTableBase: input.arena.tableBase,
        table: input.arena.table,
        vertices: input.arena.vertices,
      })
    : getKeptKernel(compute, LayerSampleKernel, LayerSampleSchema, common.dItemSize, {
        ...common,
        uVertexOffset: input.vertexOffset,
        positions: input.positions,
      });
  const count = input.vertexCount * input.instanceCount;
  // a thread an element (rgba8) or a word of four (r8)
  const threads = input.itemSize === 4 ? count : Math.ceil(((outOffset % 4) + count) / 4);
  const { x, y } = getDispatchSize(Math.ceil(threads / 64), MaxWorkgroups);
  compute.beginComputePass({ label: 'layer sampling' });
  kernel.dispatch(x, y);
  compute.endComputePass();
}
