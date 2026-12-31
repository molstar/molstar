/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { createEmptyHiZ, createHiZValues, HiZSchema, type OcclusionPyramid, setHiZValues } from './cell-cull.js';
import { createCullReads, type CullKind, getCullKind } from './latest-reads.js';
import type { GraphicsResources } from '../context.js';
import { Clip } from '@molstar/core/util/clip';
import {
  ClipStorageVec4s,
  getInstanceClipCount,
  getPixelClipCount,
  getStorageClipVersion,
  hasPixelClip,
  packStorageClipObjects,
} from '../clip-storage.js';
import { ValueCell } from '@molstar/core/util';
import type { Mutable } from '@molstar/core/util/type-helpers';
import { Mat4 } from '@molstar/core/math/linear-algebra/3d/mat4';
import { Vec2 } from '@molstar/core/math/linear-algebra/3d/vec2';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { Vec4 } from '@molstar/core/math/linear-algebra/3d/vec4';
import {
  type ComputeContext,
  type ComputeKernel,
  KernelCode,
  type KernelRequest,
  type StorageBuffer,
  StorageBufferSpec,
} from '../compute.js';
import type { GraphicsRenderItem } from '../render-item.js';
import { type LodLevelsValue, LodView } from '../renderable.js';
import type { SpheresValues } from '../renderable/spheres.js';
import type { MergedRasterInput } from '../renderable/merged-culler.js';
import { DefineSpec, UniformSpec } from '../renderable/schema.js';
import { getTransformParts, hasInstanceCells } from '../transform-parts.js';
import { CulledData, CulledRegionAnyLevel } from '../culled-data.js';
import { ReversedZeroToOne } from '../depth-range.js';
import { getScratchBuffer } from './scratch.js';
import { createPrefixSum, getDispatchSize, type PrefixSum, PrefixSumKernels } from './prefix-sum.js';
import { SerialInstances } from '../serial-instances.js';

/**
 * Small opaque spheres drawn by kernels instead of quads: a pass appends the chunks of 64
 * spheres of each drawn instance at each level it is drawn at, `sphere-raster-cull` for unmerged objects (a thread
 * per instance: the frustum, the levels' ranges), `sphere-raster-regions` for merged ones culled on the GPU (a thread
 * per slot of the culler's compacted instances); `sphere-raster-args` writes their indirect dispatch, `sphere-raster`
 * (a workgroup per 4 or 16 chunks by their spheres, a thread per sphere) writes each pixel a sphere covers into the visibility buffer: per pixel
 * the nearest sphere's id and depth, one `atomicStoreMax` of `vec2u(id, depth)` (`atomicMinMax64`). A dispatch of
 * each per object: its data pages bound as they are (`RenderItem.getDataLayer`), its values packed into the kernels'
 * uniforms, its chunks in a region of the frame's (`SphereRasterTable`).
 */
export const SphereRasterCullKernel = KernelCode('sphere-raster-cull', [64]);
export const SphereRasterRegionsKernel = KernelCode('sphere-raster-regions', [64]);
/** a raster record's blocks of 64 instances, the regions' workgroups (their first blocks a prefix sum) */
export const SphereRasterBlocksKernel = KernelCode('sphere-raster-blocks', [64]);
/** the blocks' total after their firsts, and the regions' indirect dispatch */
export const SphereRasterBlocksArgsKernel = KernelCode('sphere-raster-blocks-args', [1]);
export const SphereRasterArgsKernel = KernelCode('sphere-raster-args', [1]);
export const SphereRasterKernel = KernelCode('sphere-raster', [64]);
/** The raster for chunks of few spheres, more of them a workgroup (`SphereRasterWideChunksPerWorkgroup`) */
export const SphereRasterWideKernel = KernelCode('sphere-raster-wide', [64]);

/** Levels of an object the kernels handle: spheres' (`LodPixelChain`, four), fewer than the merged culler's (`MaxCullLevels`) */
export const MaxSphereRasterLevels = 4;

/** Bytes per pixel of the visibility buffer: the id and the depth (`vec2u`), 0 where empty */
export const SphereRasterVisibilityBytes = 8;

/**
 * u32 words per chunk: (slot, first item, items, level and stride: `level | stride << 2`), (`aInstance`, group-instance
 * offset, group offset, scale): lane `k` draws item `first + k * stride` (a level draws every stride-th item);
 * the stride's top bit (`CulledRegionAnyLevel`) a chunk drawn at its level whatever its distance
 */
export const SphereRasterChunkWords = 8;

/** What every pass reads */
const SphereRasterParams = {
  uModelView: UniformSpec('m4'),
  /** the object's transient transform after the instances' (`uObjectTransform`), as the vertex stage applies it */
  uObjectTransform: UniformSpec('m4'),
  uProjection: UniformSpec('m4'),
  /** the camera plane in model space, as `uGlobal.uCameraPlane` */
  uCameraPlane: UniformSpec('v4'),
  /** the share of the instances' distances they are spread over (`LodView.spread`) */
  uLevelSpread: UniformSpec('f'),
  uModelScale: UniformSpec('f'),
  /** the target's size in pixels */
  uViewport: UniformSpec('v2'),
  uNear: UniformSpec('f'),
  uInstanceCount: UniformSpec('i'),
  uVertexCount: UniformSpec('i'),
  /** per level (column) its range, fade and scale as `uLod`: min, max, overlap, scale (no fade or cull where 0) */
  uLevels: UniformSpec('m4'),
  /** per level its spheres (every stride-th of `tPositionGroup`; unmerged objects) and its stride */
  uLevelCounts: UniformSpec('v4'),
  uLevelStrides: UniformSpec('v4'),
  uLevelCount: UniformSpec('i'),
  /**
   * the view's conversion of a merged member's own level starts (`CulledData`'s, as `uLodView`): x the distance per Å
   * a pixel covers (0 orthographic), y the view's pixel size, z the levels' fade, w 1 where the slots are a merged
   * object's culler's (their segments' starts read), else 0
   */
  uLodView: UniformSpec('v4'),
  /** the object's slot in the counters (`CounterWords` each) and the indirect arguments (`SphereRasterArgsWords` each) */
  uObjectIndex: UniformSpec('i'),
  /** the object's region of the frame's chunks */
  uChunkBase: UniformSpec('i'),
  uChunkCapacity: UniformSpec('i'),
};

export const SphereRasterCullSchema = {
  ...SphereRasterParams,
  /** the spheres' invariant bounding sphere, before the instance transforms */
  uBoundingSphere: UniformSpec('v4'),
  uGroupCount: UniformSpec('i'),
  /** occlusion of the instances against the view's pyramid (`SphereRasterView.pyramid`) */
  ...HiZSchema,
  /** the clip objects instances are clipped by (`getInstanceClipCount`), in `clipObjects` (`ClipStorageVec4s` each) */
  uClipObjectCount: UniformSpec('i'),
  clipObjects: StorageBufferSpec('vec4<f32>', 'read'),
  transforms: StorageBufferSpec('vec4<f32>', 'read'),
  instances: StorageBufferSpec('u32', 'read'),
  counter: StorageBufferSpec('atomic<u32>', 'read-write'),
  chunks: StorageBufferSpec('vec4<u32>', 'read-write'),
};

export const SphereRasterRegionsSchema = {
  ...SphereRasterParams,
  uSegmentCount: UniformSpec('i'),
  uRecordWords: UniformSpec('i'),
  /** the levels of the segments' scales (`tSegment`), 0 without levels */
  uSegmentLevels: UniformSpec('i'),
  /** `tSegment`'s first word in `segmentPage` */
  uSegmentOffset: UniformSpec('i'),
  /** the raster regions' first record (`MergedRasterInput`) */
  uRecordBase: UniformSpec('i'),
  /** the raster records (the levels' times the segments) */
  uRecordCount: UniformSpec('i'),
  /** the chunks all instances take at the least (`MergedRasterInput.leastChunks`) */
  uLeastChunks: UniformSpec('i'),
  records: StorageBufferSpec('u32', 'read'),
  /** a raster record's first block (a workgroup of its instances), the blocks' total after them */
  blockFirsts: StorageBufferSpec('u32', 'read'),
  /** the culler's instance indices and the instances' data (`MergedRasterInput`, `CulledData`) */
  indices: StorageBufferSpec('u32', 'read'),
  data: StorageBufferSpec('vec4<f32>', 'read'),
  segmentPage: StorageBufferSpec('u32', 'read'),
  counter: StorageBufferSpec('atomic<u32>', 'read-write'),
  chunks: StorageBufferSpec('vec4<u32>', 'read-write'),
};

export const SphereRasterBlocksSchema = {
  uRecordCount: UniformSpec('i'),
  uRecordWords: UniformSpec('i'),
  uRecordBase: UniformSpec('i'),
  uSegmentCount: UniformSpec('i'),
  uObjectIndex: UniformSpec('i'),
  records: StorageBufferSpec('u32', 'read'),
  blocks: StorageBufferSpec('u32', 'read-write'),
  counter: StorageBufferSpec('atomic<u32>', 'read-write'),
};

export const SphereRasterBlocksArgsSchema = {
  uRecordCount: UniformSpec('i'),
  /** the prefix sum's total (its first word) */
  totals: StorageBufferSpec('u32', 'read'),
  blockFirsts: StorageBufferSpec('u32', 'read-write'),
  dispatchArgs: StorageBufferSpec('u32', 'read-write'),
};

export const SphereRasterArgsSchema = {
  uObjectIndex: UniformSpec('i'),
  uChunkCapacity: UniformSpec('i'),
  /** 1: the chunks so far marked as drawn, before a phase appending more */
  uMark: UniformSpec('i'),
  counter: StorageBufferSpec('u32', 'read-write'),
  args: StorageBufferSpec('u32', 'read-write'),
};

export const SphereRasterSchema = {
  ...SphereRasterParams,
  /** the largest half size in pixels the raster draws, the rest left to the impostors (`rasterizesSphere`) */
  uMaxRadius: UniformSpec('f'),
  /**
   * a band's dither at the frame's pixels, as the fragments' (`SphereRasterView.dither`): the view's top-left in its
   * target and the target's height; the frame's rect's origin and the view's offset
   */
  uDitherOrigin: UniformSpec('v4'),
  uDitherFrame: UniformSpec('v4'),
  /** the rows of instances of one sphere (`appendChunks`), 64 a workgroup, not the chunks */
  uSingles: UniformSpec('i'),
  uPositionOffset: UniformSpec('i'),
  /**
   * the centers: 0 `tPositionGroup`'s, else quantized (`tSite`, spheres' `dSites`) by 1 the object's origin and
   * scale (`uSiteOrigin`, `uSiteScale`), 2 the slot's segment's (merged, `CulledData`)
   */
  uSites: UniformSpec('i'),
  uSiteOrigin: UniformSpec('v3'),
  uSiteScale: UniformSpec('f'),
  uSizeOffset: UniformSpec('i'),
  /** `uSizeIndexType`, -1 for a uniform size (`uSize`) */
  uSizeIndexType: UniformSpec('i'),
  uSize: UniformSpec('f'),
  uSizeFactor: UniformSpec('f'),
  /** whether the object has clip objects of pixel clipping (`hasPixelClip`) */
  dClipObjects: DefineSpec('boolean'),
  /** the farthest back of the spheres at a pixel kept, not the nearest front (`SphereRasterView.isBack`) */
  dDepthBack: DefineSpec('boolean'),
  /**
   * pixel clipping as the impostors' (`sphereImpostor`, `dClipSphere`): the clip objects (`getPixelClipCount`, in
   * `clipObjects`), whether they clip spheres whole by their centers instead (`dClipPrimitive`), whether a clipped
   * front shows the cap of a solid interior (`dSolidInterior`) or else the back (`uDoubleSided`); the model space of the
   * hits from the view's (`uModelView` inverted)
   */
  uClipObjectCount: UniformSpec('i'),
  uClipPrimitive: UniformSpec('i'),
  uSolidInterior: UniformSpec('i'),
  uDoubleSided: UniformSpec('i'),
  uInvModelView: UniformSpec('m4'),
  /**
   * a clipping layer (`dClipping`, `tClipping` from the data pages): its offset (-1 without), whether by instance
   * (`uInstanceGranularity`, else by group and instance); per sphere its flag exempting clip objects (`clipFlag`)
   */
  uClippingOffset: UniformSpec('i'),
  uClippingInstance: UniformSpec('i'),
  clipping: StorageBufferSpec('u32', 'read'),
  clipObjects: StorageBufferSpec('vec4<f32>', 'read'),
  transforms: StorageBufferSpec('vec4<f32>', 'read'),
  positions: StorageBufferSpec('u32', 'read'),
  sizes: StorageBufferSpec('u32', 'read'),
  counter: StorageBufferSpec('u32', 'read'),
  chunks: StorageBufferSpec('vec4<u32>', 'read'),
  vis: StorageBufferSpec('atomic<vec2<u32>>', 'read-write'),
};

/**
 * Spheres of more than one pixel are drawn by their workgroup's threads together, their pixels in a row strided over
 * them, not each by its thread (a warp as long as its largest sphere); those of
 * more than this one after another, each strided over the threads (64 of them in a row would not fit the 25 bits)
 */
export const SphereRasterLargePixels = 4096;

/**
 * Chunks a workgroup of the raster draws, their spheres dealt over its threads 64 at a time: most chunks hold few
 * spheres (an instance's at a coarse level; the yeast cell about 7), a workgroup each mostly idle threads.
 * Two kernels, the count a constant of each (a count read at run time cost
 * 5-10 %): an object's chunks by `SphereRasterWideChunksPerWorkgroup` where they hold `SphereRasterWideSpheres`
 * spheres or fewer on average (the arguments, `sphere_raster_args_wgsl`, give the other kernel no workgroups), else by
 * this. More chunks a workgroup lose its parallelism: MG_1184 zoomed to 0.3 (38 spheres a chunk) 1 a workgroup 1.79 ms,
 * 4 1.50, 8 1.66, 16 2.05; the yeast cell (7) 6.36, 4.05, 3.66, 3.52
 */
export const SphereRasterChunksPerWorkgroup = 4;
export const SphereRasterWideChunksPerWorkgroup = 16;
export const SphereRasterWideSpheres = 16;

/** An object's indirect arguments: the raster's chunks, its singles, the wide raster's chunks (4 words each) */
export const SphereRasterArgsWords = 12;
const ArgsBytes = SphereRasterArgsWords * 4;

const SphereRasterChunkKernels: readonly KernelRequest[] = [
  { code: SphereRasterCullKernel, schema: SphereRasterCullSchema },
  { code: SphereRasterRegionsKernel, schema: SphereRasterRegionsSchema },
  { code: SphereRasterBlocksKernel, schema: SphereRasterBlocksSchema },
  { code: SphereRasterBlocksArgsKernel, schema: SphereRasterBlocksArgsSchema },
  ...PrefixSumKernels,
  { code: SphereRasterArgsKernel, schema: SphereRasterArgsSchema },
];

function createSphereRasterKernels(dDepthBack: boolean, dClipObjects: boolean): readonly KernelRequest[] {
  const defines = { dDepthBack, dClipObjects };
  return [
    ...SphereRasterChunkKernels,
    { code: SphereRasterKernel, schema: SphereRasterSchema, defines },
    { code: SphereRasterWideKernel, schema: SphereRasterSchema, defines },
  ];
}

/** by `getRasterIndex` */
const SphereRasterKernels = [
  createSphereRasterKernels(false, false),
  createSphereRasterKernels(true, false),
  createSphereRasterKernels(false, true),
  createSphereRasterKernels(true, true),
];

function getRasterIndex(isBack: boolean, isClipped: boolean) {
  return (isBack ? 1 : 0) + (isClipped ? 2 : 0);
}

/**
 * The kernels to prepare (`ComputeContext.prepareKernels`) for the objects of a view: the farthest backs or the nearest
 * fronts (`SphereRasterView.isBack`), of objects with clip objects of pixel clipping (`hasPixelClip`) or without.
 * Kernels of their own, as they take the longest to compile and most views need neither. The same array every call
 */
export function getSphereRasterKernels(isBack: boolean, isClipped: boolean): readonly KernelRequest[] {
  return SphereRasterKernels[getRasterIndex(isBack, isClipped)];
}

/** The view the spheres are drawn in */
export interface SphereRasterView {
  /** the camera's view times the renderer's model matrix (`uModelView`) */
  readonly modelView: Mat4;
  /**
   * the camera's GL projection, perspective or orthographic (parallel rays); bound with reversed `[0, 1]` depth as
   * the WebGPU programs' (`ReversedZeroToOne`), so that a hit's depth is its `frag_depth`
   */
  readonly projection: Mat4;
  /** in model space (`uCameraPlane`) */
  readonly cameraPlane: Vec4;
  readonly modelScale: number;
  readonly near: number;
  /** the target's size in pixels */
  readonly width: number;
  readonly height: number;
  /** the largest half size on screen the raster draws, in pixels of the target */
  readonly maxRadius: number;
  /** the conversion of levels by size on screen (`Renderer`'s) */
  readonly lod: LodView;
  /**
   * where the target's pixels are in the frame, for a band's dither (`level_dither_wgsl`, as the fragments'
   * `ditherThreshold`): the view's top-left in its target, the target's height, the frame's rect and the view's offset
   * (`uGlobal`'s)
   */
  readonly dither?: {
    readonly origin: readonly [number, number];
    readonly height: number;
    readonly frameRect: ArrayLike<number>;
    readonly viewOffset: ArrayLike<number>;
  };
  /**
   * the pyramid unmerged objects' instances are tested for occlusion against (that of GPU culling, the previous frame's,
   * `Renderer.setOcclusionPyramid`); merged objects' raster regions are of their culler's test
   */
  readonly pyramid?: OcclusionPyramid;
  /**
   * the farthest backs drawn, not the nearest fronts (the fragments' `uDepthBack`: illumination's thickness), of a view
   * culled without a pyramid: what the front hides counts too
   */
  readonly isBack?: boolean;
}

export interface SphereRasterObject {
  readonly item: GraphicsRenderItem;
  readonly values: SpheresValues;
  /** a merged object culled on the GPU this frame: its culler's compacted instances (`Renderable.getRasterInput`) */
  readonly culled?: MergedRasterInput;
}

/**
 * A frame's chunks: per object a region, the chunks two vec4u each (`SphereRasterChunkWords`); a sphere's id is its
 * chunk's index times 64 plus its lane, plus 1 (0 is no sphere), so ids are bounded by the frame's chunks
 */
export interface SphereRasterTable {
  readonly ranges: readonly SphereRasterRange[];
  readonly chunks: StorageBuffer;
}

/** An object's region of the frame's chunks, and what the resolve reads of it (`SphereResolveSchema`) */
export interface SphereRasterRange {
  readonly object: number;
  readonly chunkBase: number;
  readonly chunkCapacity: number;
  /** whether its spheres were drawn (not where its data does not fit or it has none) */
  readonly drawn: boolean;
  /** per level its range, fade and scale (`SphereRasterParams.uLevels`) */
  readonly levels: Mat4;
  /** the instances' transforms the chunks' slots index (affine rows) */
  readonly transforms: StorageBuffer | undefined;
}

/**
 * The object (its index in the drawn objects), instance slot, item, level and `aInstance` of `id`, by the chunks of
 * `table` as read back (`chunks`); undefined for none
 */
export function decodeSphereRasterId(table: SphereRasterTable, chunks: Uint32Array, id: number) {
  if (id === 0) return undefined;
  const chunk = Math.floor((id - 1) / 64);
  const range = table.ranges.find((r) => chunk >= r.chunkBase && chunk < r.chunkBase + r.chunkCapacity);
  if (!range) return undefined;
  const o = chunk * SphereRasterChunkWords;
  const item = chunks[o + 1] + ((id - 1) % 64) * ((chunks[o + 3] & (CulledRegionAnyLevel - 1)) >>> 2);
  return { object: range.object, slot: chunks[o], item, level: chunks[o + 3] & 3, instance: chunks[o + 4] };
}

/** Whether the kernels can draw `values` at all: levels within `MaxSphereRasterLevels` */
export function canRasterSpheres(values: SpheresValues) {
  const levels = values.lodLevels.ref.value as LodLevelsValue | undefined;
  return (levels?.length ?? 0) <= MaxSphereRasterLevels;
}

type Cells<S> = { [k in keyof S]: ValueCell<any> };

/** The kernels writing an object's chunks into the visibility buffer: `sphere-raster`, `sphere-raster-wide`, singles */
type RasterKernels = { raster: ComputeKernel; wide: ComputeKernel; singles: ComputeKernel };

type ObjectKernels = {
  /** a merged object's regions' dispatch: its raster records' blocks and their dispatch (`dispatchRegions`) */
  blocks?: {
    kernel: ComputeKernel;
    argsKernel: ComputeKernel;
    values: Cells<typeof SphereRasterBlocksSchema>;
    argsValues: Cells<typeof SphereRasterBlocksArgsSchema>;
  };
  /** the pass appending the chunks: `sphere-raster-cull` or `sphere-raster-regions` */
  chunk: ComputeKernel;
  args: ComputeKernel;
  /** by `getRasterIndex`, each made when first drawn with (`getRasterKernels`), all of `rasterValues` */
  rasters: (RasterKernels | undefined)[];
  chunkValues: Cells<typeof SphereRasterCullSchema> | Cells<typeof SphereRasterRegionsSchema>;
  rasterValues: Omit<Cells<typeof SphereRasterSchema>, 'dClipObjects' | 'dDepthBack'>;
  argsValues: Cells<typeof SphereRasterArgsSchema>;
  /** unmerged objects: the transforms' rows and `aInstance`, packed where they changed */
  transforms?: StorageBuffer;
  instances?: StorageBuffer;
  instanceVersions: [number, number];
  /** the clip objects (`packStorageClipObjects`), written where they changed */
  clipObjects: StorageBuffer;
  clipVersion: string;
};

export interface SphereRaster {
  /** What a render item's objects hold (its kernels and buffers), once it is gone */
  release: (itemId: number) => void;
  /**
   * Records the dispatches of `objects` into `vis` (`SphereRasterVisibilityBytes` per pixel of the view, cleared by the
   * caller) in a compute pass of its own; their render items updated (their data layers current), merged ones culled
   * for this frame
   */
  draw: (
    objects: readonly SphereRasterObject[],
    view: SphereRasterView,
    vis: StorageBuffer,
    /** a second phase (`second`) or `skipSecond` follows */
    twoPhase?: boolean,
  ) => SphereRasterTable;
  /**
   * The second phase of GPU culling (`MergedCuller.dispatchSecond`): the instances it found appended to the merged
   * objects' chunks and drawn into the same buffer, the chunks so far not again (the nearest stays, whichever phase)
   */
  second: () => void;
  /** No second phase after a `draw` announcing it */
  skipSecond: () => void;
  destroy: () => void;
}

/**
 * An object's counters: chunk rows written, single rows written, those two drawn already, all rows asked for, the
 * spheres of the chunk rows; merged objects': the rows its instances take at the least (`getLeastChunks`), those more
 * they asked for at their levels
 */
export const SphereRasterCounterWords = 8;
const CounterWords = SphereRasterCounterWords;

/** The least chunks of a merged object to start with, 2 MB */
const InitialChunkCapacity = 65536;
/** The most chunks of a merged object kept free above its need, 128 MB: below that as many as it needs */
const MaxSpareChunks = 1 << 22;

/**
 * The chunks a merged object is given for a view needing `need`: twice as many, of many at most `MaxSpareChunks` more
 * (the yeast cell's 35 M, all its copies in a frame nothing is known hidden in: 1.1 GB, not 2.1)
 */
export function getChunkRoom(need: number) {
  return need + Math.min(need, MaxSpareChunks);
}

/**
 * The chunks a merged object starts with: those its instances take at the least (`MergedRasterInput.leastChunks`) and
 * an eighth more (those at two levels)
 */
export function getInitialChunkCapacity(leastChunks: number) {
  return Math.max(InitialChunkCapacity, getChunkRoom(Math.ceil(leastChunks * 1.125)));
}

/**
 * The chunks a merged object is given: those the counts read back asked for (`grown`), at the least the ones it starts
 * with now (`leastChunks` grows with the regions' rooms and the copies, a frame or more before a count tells), at most
 * `all` of it. Why: with room for fewer than the least of each, instances are left out of the frame
 */
export function getChunkCapacity(grown: number | undefined, leastChunks: number, all: number) {
  return Math.min(Math.max(grown ?? 0, getInitialChunkCapacity(leastChunks)), all);
}

/**
 * The chunks each object gets of at most `most` together, for those `wanted`: what it takes at the `least` first
 * (below that instances are left out, not drawn coarser), the rest shared by what each wants more. Where the least
 * alone are past `most`, shares of them: instances are left out
 */
export function shareChunks(wanted: readonly number[], least: readonly number[], most: number): number[] {
  let total = 0;
  let kept = 0;
  for (let i = 0; i < wanted.length; ++i) {
    total += wanted[i];
    kept += Math.min(wanted[i], least[i]);
  }
  if (total <= most) return wanted.slice();
  if (kept >= most) return wanted.map((w, i) => Math.floor(Math.min(w, least[i]) * (most / kept)));
  const share = (most - kept) / (total - kept);
  return wanted.map((w, i) => {
    const l = Math.min(w, least[i]);
    return Math.floor(l + (w - l) * share);
  });
}

export function createSphereRaster(compute: ComputeContext, resources: GraphicsResources): SphereRaster {
  const kernels = new Map<string, ObjectKernels>();
  function destroyKernels(k: ObjectKernels) {
    k.chunk.destroy();
    k.args.destroy();
    for (const r of k.rasters) {
      r?.raster.destroy();
      r?.wide.destroy();
      r?.singles.destroy();
    }
    k.transforms?.destroy();
    k.instances?.destroy();
    k.clipObjects.destroy();
    if (k.blocks) {
      k.blocks.kernel.destroy();
      k.blocks.argsKernel.destroy();
      k.blocks.values.blocks.ref.value.destroy();
      k.blocks.argsValues.blockFirsts.ref.value.destroy();
      k.blocks.argsValues.dispatchArgs.ref.value.destroy();
    }
  }
  /** bound while there is no pyramid */
  const emptyHiZ = createEmptyHiZ(resources);
  const range = [0, 0, 0];
  const levels = Mat4();
  const levelCounts = Vec4();
  const levelStrides = Vec4();
  let counter: StorageBuffer | undefined;
  let args: StorageBuffer | undefined;
  let prefixSum: PrefixSum | undefined;
  /**
   * a merged object's regions' dispatch: its raster records' blocks (a workgroup of a record's instances each), their
   * firsts by a prefix sum, the dispatch from their total; the regions' kernel a workgroup a block (in the open pass)
   */
  function dispatchRegions(k: ObjectKernels, culled: MergedRasterInput, records: StorageBuffer) {
    const b = k.blocks!;
    const n = Math.max(1, culled.levels * culled.segmentCount);
    const grow = (cell: ValueCell<StorageBuffer>, bytes: number, label: string) => {
      if (cell.ref.value.byteLength >= bytes) return;
      cell.ref.value.destroy();
      ValueCell.update(cell, compute.createBuffer(Math.ceil((bytes * 1.25) / 16) * 16, label));
    };
    grow(b.values.blocks, n * 4, 'sphere raster blocks');
    grow(b.argsValues.blockFirsts, (n + 1) * 4, 'sphere raster block firsts');
    ValueCell.updateIfChanged(b.values.uRecordCount, n);
    ValueCell.updateIfChanged(b.values.uRecordWords, culled.recordWords);
    ValueCell.updateIfChanged(b.values.uRecordBase, culled.recordBase);
    ValueCell.updateIfChanged(b.values.uSegmentCount, culled.segmentCount);
    ValueCell.updateIfChanged(b.values.records, records);
    b.kernel.dispatch(Math.ceil(n / 64));
    prefixSum ??= createPrefixSum(compute);
    const totals = prefixSum.run(b.values.blocks.ref.value, b.argsValues.blockFirsts.ref.value, n);
    ValueCell.updateIfChanged(b.argsValues.uRecordCount, n);
    ValueCell.update(b.argsValues.totals, totals);
    b.argsKernel.dispatch(1);
    const v = k.chunkValues as Cells<typeof SphereRasterRegionsSchema>;
    ValueCell.updateIfChanged(v.uRecordCount, n);
    ValueCell.updateIfChanged(v.blockFirsts, b.argsValues.blockFirsts.ref.value);
    k.chunk.dispatchIndirect(b.argsValues.dispatchArgs.ref.value, 0);
  }
  /**
   * The second phase's records of the merged objects of the last `draw` whose culler holds them (`secondDispatched`),
   * rastered after the first's into the same chunks
   */
  function drawSecond() {
    let begun = false;
    for (const { k, raster, index, culled } of prepared) {
      if (!culled?.secondDispatched) continue;
      if (!begun) compute.beginComputePass({ label: 'sphere raster, second phase' });
      begun = true;
      ValueCell.updateIfChanged(k.argsValues.uMark, 1);
      k.args.dispatch(1);
      ValueCell.updateIfChanged(k.argsValues.uMark, 0);
      ValueCell.updateIfChanged(
        (k.chunkValues as Cells<typeof SphereRasterRegionsSchema>).records,
        culled.secondRecords,
      );
      dispatchRegions(k, culled, culled.secondRecords);
      k.args.dispatch(1);
      dispatchRaster(raster, index);
    }
    if (begun) compute.endComputePass();
  }
  /** the chunks of the object at `index` written by its arguments (`sphere-raster-args`) */
  function dispatchRaster({ raster, wide, singles }: RasterKernels, index: number) {
    raster.dispatchIndirect(args!, index * ArgsBytes);
    wide.dispatchIndirect(args!, index * ArgsBytes + 32);
    singles.dispatchIndirect(args!, index * ArgsBytes + 16);
  }
  /** the objects of the last `draw` */
  const prepared: {
    k: ObjectKernels;
    raster: RasterKernels;
    threads: number;
    index: number;
    culled?: MergedRasterInput;
  }[] = [];
  let offerCounts: (() => void) | undefined;

  function getKernels(object: SphereRasterObject, vis: StorageBuffer, chunks: StorageBuffer) {
    const { item, culled } = object;
    const key = `${item.id}${culled ? ':merged' : ''}`;
    let k = kernels.get(key);
    if (k) return k;
    const common = {
      uModelView: ValueCell.create(Mat4()),
      uObjectTransform: ValueCell.create(Mat4.identity()),
      uProjection: ValueCell.create(Mat4()),
      uCameraPlane: ValueCell.create(Vec4()),
      uLevelSpread: ValueCell.create(0),
      uModelScale: ValueCell.create(1),
      uViewport: ValueCell.create(Vec2()),
      uNear: ValueCell.create(0),
      uInstanceCount: ValueCell.create(0),
      uVertexCount: ValueCell.create(0),
      uLevels: ValueCell.create(Mat4()),
      uLevelCounts: ValueCell.create(Vec4()),
      uLevelStrides: ValueCell.create(Vec4()),
      uLevelCount: ValueCell.create(0),
      uLodView: ValueCell.create(Vec4()),
      uObjectIndex: ValueCell.create(0),
      uChunkBase: ValueCell.create(0),
      uChunkCapacity: ValueCell.create(0),
    };
    const counterCell = ValueCell.create(counter!);
    const chunksCell = ValueCell.create(chunks);
    const transforms = culled ? undefined : compute.createBuffer(16 * 3, 'sphere raster transforms');
    const instances = culled ? undefined : compute.createBuffer(16, 'sphere raster instances');
    const clipObjects = compute.createBuffer(Clip.MaxObjectCount * ClipStorageVec4s * 16, 'sphere raster clip objects');
    // a culler's data (`CulledData`) or the raster's own transforms, read by the chunks' slots
    const transformsCell = ValueCell.create(culled ? culled.data : transforms!);
    const chunkValues = culled
      ? {
          ...common,
          uSegmentCount: ValueCell.create(0),
          uRecordWords: ValueCell.create(0),
          uSegmentLevels: ValueCell.create(0),
          uSegmentOffset: ValueCell.create(0),
          uRecordBase: ValueCell.create(0),
          uRecordCount: ValueCell.create(0),
          uLeastChunks: ValueCell.create(0),
          records: ValueCell.create(culled.records),
          blockFirsts: ValueCell.create(culled.records),
          indices: ValueCell.create(culled.indices),
          data: ValueCell.create(culled.data),
          segmentPage: ValueCell.create(culled.records),
          counter: counterCell,
          chunks: chunksCell,
        }
      : {
          ...common,
          uBoundingSphere: ValueCell.create(Vec4()),
          uGroupCount: ValueCell.create(0),
          ...createHiZValues(emptyHiZ),
          uClipObjectCount: ValueCell.create(0),
          clipObjects: ValueCell.create(clipObjects),
          transforms: transformsCell,
          instances: ValueCell.create(instances!),
          counter: counterCell,
          chunks: chunksCell,
        };
    const rasterValues = {
      ...common,
      uMaxRadius: ValueCell.create(0),
      uDitherOrigin: ValueCell.create(Vec4()),
      uDitherFrame: ValueCell.create(Vec4()),
      uSingles: ValueCell.create(0),
      uPositionOffset: ValueCell.create(0),
      uSites: ValueCell.create(0),
      uSiteOrigin: ValueCell.create(Vec3()),
      uSiteScale: ValueCell.create(1),
      uSizeOffset: ValueCell.create(0),
      uSizeIndexType: ValueCell.create(0),
      uSize: ValueCell.create(1),
      uSizeFactor: ValueCell.create(1),
      uClipObjectCount: ValueCell.create(0),
      uClipPrimitive: ValueCell.create(0),
      uSolidInterior: ValueCell.create(0),
      uDoubleSided: ValueCell.create(0),
      uInvModelView: ValueCell.create(Mat4()),
      uClippingOffset: ValueCell.create(-1),
      uClippingInstance: ValueCell.create(0),
      clipping: ValueCell.create(transforms ?? culled!.data),
      clipObjects: ValueCell.create(clipObjects),
      transforms: transformsCell,
      positions: ValueCell.create(transforms ?? culled!.data),
      sizes: ValueCell.create(transforms ?? culled!.data),
      counter: counterCell,
      chunks: chunksCell,
      vis: ValueCell.create(vis),
    };
    const argsValues = {
      uObjectIndex: common.uObjectIndex,
      uChunkCapacity: common.uChunkCapacity,
      uMark: ValueCell.create(0),
      counter: counterCell,
      args: ValueCell.create(args!),
    };
    let blocks: ObjectKernels['blocks'];
    if (culled) {
      const values = {
        uRecordCount: ValueCell.create(0),
        uRecordWords: ValueCell.create(0),
        uRecordBase: ValueCell.create(0),
        uSegmentCount: ValueCell.create(0),
        uObjectIndex: common.uObjectIndex,
        records: ValueCell.create(culled.records),
        blocks: ValueCell.create(compute.createBuffer(16, 'sphere raster blocks')),
        counter: counterCell,
      };
      const argsValues = {
        uRecordCount: ValueCell.create(0),
        totals: ValueCell.create(culled.records),
        blockFirsts: ValueCell.create(compute.createBuffer(16, 'sphere raster block firsts')),
        dispatchArgs: ValueCell.create(compute.createBuffer(16, 'sphere raster regions dispatch')),
      };
      blocks = {
        kernel: compute.createKernel(SphereRasterBlocksKernel, SphereRasterBlocksSchema, values),
        argsKernel: compute.createKernel(SphereRasterBlocksArgsKernel, SphereRasterBlocksArgsSchema, argsValues),
        values,
        argsValues,
      };
    }
    k = {
      blocks,
      chunk: culled
        ? compute.createKernel(SphereRasterRegionsKernel, SphereRasterRegionsSchema, chunkValues as never)
        : compute.createKernel(SphereRasterCullKernel, SphereRasterCullSchema, chunkValues as never),
      args: compute.createKernel(SphereRasterArgsKernel, SphereRasterArgsSchema, argsValues),
      rasters: [],
      chunkValues,
      rasterValues,
      argsValues,
      transforms,
      instances,
      instanceVersions: [-1, -1],
      clipObjects,
      clipVersion: '',
    };
    kernels.set(key, k);
    return k;
  }

  /** the object's raster kernels of a view (`getSphereRasterKernels`): front and back views of a frame take turns */
  function getRasterKernels(k: ObjectKernels, isBack: boolean, isClipped: boolean) {
    const index = getRasterIndex(isBack, isClipped);
    let r = k.rasters[index];
    if (!r) {
      const values = {
        ...k.rasterValues,
        dDepthBack: ValueCell.create(isBack),
        dClipObjects: ValueCell.create(isClipped),
      };
      r = {
        raster: compute.createKernel(SphereRasterKernel, SphereRasterSchema, values),
        wide: compute.createKernel(SphereRasterWideKernel, SphereRasterSchema, values),
        singles: compute.createKernel(SphereRasterKernel, SphereRasterSchema, {
          ...values,
          uSingles: ValueCell.create(1),
        }),
      };
      k.rasters[index] = r;
    }
    return r;
  }

  /**
   * unmerged objects: the instances' transforms (`CulledData`, a segment a part: a merged object's members, by their
   * encoding) and `aInstance`, written where they changed
   */
  function updateInstances(k: ObjectKernels, values: SpheresValues) {
    const count = values.instanceCount.ref.value;
    const { aTransform, aInstance } = values;
    if (k.instanceVersions[0] === aTransform.ref.version && k.instanceVersions[1] === aInstance.ref.version) return;
    const n = Math.max(1, count);
    const parts = getTransformParts(values, count);
    const segments = {
      count: parts.length,
      instanceBases: parts.map((p) => p.first),
      instanceCounts: parts.map((p) => p.transforms.count),
    };
    const layout = CulledData.layout(parts, SerialInstances.getOrder(aInstance), segments, undefined, count, 1 << 18);
    if (k.transforms!.byteLength < layout.vec4s * 16) {
      k.transforms!.destroy();
      k.transforms = compute.createBuffer(layout.vec4s * 16, 'sphere raster transforms');
      ValueCell.update(k.rasterValues.transforms, k.transforms);
    }
    const transforms = k.transforms!;
    layout.write((d, o) => transforms.write(d, o));
    if (k.instances!.byteLength < Math.ceil(n / 4) * 16) {
      k.instances!.destroy();
      k.instances = compute.createBuffer(Math.ceil(n / 4) * 16, 'sphere raster instances');
      ValueCell.update((k.chunkValues as Cells<typeof SphereRasterCullSchema>).instances, k.instances);
    }
    if (count > 0) {
      k.instances!.write((aInstance.ref.value as Uint32Array).subarray(0, count));
    }
    k.instanceVersions[0] = aTransform.ref.version;
    k.instanceVersions[1] = aInstance.ref.version;
  }

  /**
   * the levels' uniforms into `levels`, `levelCounts` and `levelStrides` (the spheres of unmerged objects' levels: every
   * stride-th), their count
   */
  function getLevels(lodLevels: LodLevelsValue | undefined, values: SpheresValues, view: SphereRasterView) {
    Mat4.setZero(levels);
    Vec4.set(levelCounts, 0, 0, 0, 0);
    Vec4.set(levelStrides, 1, 1, 1, 1);
    if (!lodLevels || lodLevels.length === 0) {
      // the object's own range, as its draw block's `uLod`
      const lod = values.uLod.ref.value;
      levels[0] = lod[0];
      levels[1] = lod[1];
      levels[2] = lod[2];
      levels[3] = lod[3];
      levelCounts[0] = values.uVertexCount.ref.value;
      return 1;
    }
    const n = Math.min(lodLevels.length, MaxSphereRasterLevels);
    for (let j = 0; j < n; ++j) {
      LodView.getRange(lodLevels, j, view.lod, range);
      levels[j * 4] = range[0];
      levels[j * 4 + 1] = range[1];
      levels[j * 4 + 3] = lodLevels[j][3];
      // vertices of the quads, 6 a sphere
      levelCounts[j] = lodLevels[j][2] / 6;
      levelStrides[j] = lodLevels[j][4] ?? 1;
    }
    return n;
  }

  /**
   * The levels of an unmerged object: none without an instance grid, which is not culled and draws its spheres whole
   * (`createRenderable`'s `cull`)
   */
  function getUnmergedLevels(values: SpheresValues) {
    if (!hasInstanceCells(values)) return undefined;
    return values.lodLevels.ref.value as LodLevelsValue | undefined;
  }

  /**
   * Merged objects' chunks: every instance at its finest in view would be gigabytes, where views use a fraction. They
   * start with room for each instance at the coarsest level (`getInitialChunkCapacity`) and follow the counts read back
   * after a dispatch (`offerChunkCounts`), never fewer again: a jump out needs near all instances for a frame, none
   * known hidden. A view leaving less free than `getChunkRoom` gets more for the next frame, asked for; in one needing
   * more than all, the instances without room for their level's are drawn at the coarsest for that frame, none left out
   */
  const chunkCapacities = new Map<string, number>();
  const chunkDispatches = new Map<string, number>();
  /** the chunks the draws asked for (`counter`), read back */
  const chunkReads = createCullReads(compute, resources.pending, { label: 'sphere raster chunk counts' });
  const getObjectKey = ({ item, culled }: SphereRasterObject) => `${item.id}${culled ? ':merged' : ''}`;
  /**
   * What a draw of `objects` asked for, to be read back where some were culled anew since the last one read (a culled
   * view drawn again asks for the same); `wanted`: their chunks by `getCapacity`, `capacities`: those there was room for
   */
  function offerChunkCounts(
    kind: CullKind,
    objects: readonly SphereRasterObject[],
    wanted: readonly number[],
    capacities: readonly number[],
  ) {
    let isCulled = false;
    for (const o of objects) {
      if (!o.culled) continue;
      const key = getObjectKey(o);
      if (chunkDispatches.get(key) === o.culled.dispatchVersion) continue;
      chunkDispatches.set(key, o.culled.dispatchVersion);
      isCulled = true;
    }
    if (!isCulled) return;
    const range = { buffer: counter!, byteOffset: 0, byteLength: objects.length * CounterWords * 4 };
    chunkReads.offer(kind, [range], ([data]) => {
      const counts = new Uint32Array(data);
      let isGrown = false;
      for (let i = 0; i < objects.length; ++i) {
        const { culled } = objects[i];
        const key = getObjectKey(objects[i]);
        // released since
        if (!culled || !kernels.has(key)) continue;
        // with room for all at the least, as the kernel keeps it: what more was asked for, given or not
        const o = i * CounterWords;
        const need = Math.max(culled.leastChunks, counts[o + 6]) + counts[o + 7];
        if (getChunkRoom(need) <= capacities[i]) continue;
        // an eighth more than that: a need growing slowly not a larger buffer a frame
        const capacity = Math.min(Math.ceil(getChunkRoom(need) * 1.125), culled.chunkCapacity);
        chunkCapacities.set(key, Math.max(capacity, chunkCapacities.get(key) ?? 0));
        // not where it was drawn with as many (its most, or shared with others within the largest buffer)
        if (getCapacity(objects[i]) > wanted[i]) isGrown = true;
      }
      if (isGrown) void resources.pending.track(Promise.resolve(), 'sphere raster chunks grown');
    });
  }

  /** the chunks of `object`: with each instance at each level it can be drawn at, merged objects' as they need */
  function getCapacity(object: SphereRasterObject) {
    const { values, culled } = object;
    if (culled) {
      return getChunkCapacity(chunkCapacities.get(getObjectKey(object)), culled.leastChunks, culled.chunkCapacity);
    }
    const lodLevels = getUnmergedLevels(values);
    let perInstance = 0;
    if (!lodLevels || lodLevels.length === 0) perInstance = Math.ceil(values.uVertexCount.ref.value / 64);
    else for (const l of lodLevels) perInstance += Math.ceil(l[2] / 6 / 64);
    return perInstance * values.instanceCount.ref.value;
  }

  return {
    draw: (objects, view, vis, twoPhase = false) => {
      // the counts of the draw before not read yet
      chunkReads.keep();
      const words = Math.max(1, objects.length) * CounterWords;
      if (!counter || counter.byteLength < words * 4) {
        counter?.destroy();
        args?.destroy();
        counter = compute.createBuffer(words * 4, 'sphere raster counters');
        args = compute.createBuffer(Math.max(1, objects.length) * ArgsBytes, 'sphere raster args');
        for (const k of kernels.values()) {
          ValueCell.update(k.rasterValues.counter, counter);
          ValueCell.update(k.argsValues.args, args);
        }
      }
      counter.clear();

      // a region per object
      const ranges: Mutable<SphereRasterRange>[] = [];
      const wanted = objects.map(getCapacity);
      // within the largest buffer a kernel binds (2 GiB on most devices: 67 M chunks); an unmerged object has no
      // coarser level to draw what finds no room at: all it takes its least
      const maxChunks = Math.floor(compute.maxStorageBufferSize / 32);
      const least = objects.map(({ culled }, i) => culled?.leastChunks ?? wanted[i]);
      const capacities = shareChunks(wanted, least, maxChunks);
      let chunkCount = 0;
      for (let i = 0; i < objects.length; ++i) {
        const chunkCapacity = capacities[i];
        ranges.push({
          object: i,
          chunkBase: chunkCount,
          chunkCapacity,
          drawn: false,
          levels: Mat4(),
          transforms: undefined,
        });
        chunkCount += chunkCapacity;
      }
      const chunks = getScratchBuffer(compute, 'sphere raster chunks', Math.max(1, chunkCount) * 32);

      prepared.length = 0;
      for (let i = 0; i < objects.length; ++i) {
        const object = objects[i];
        const { item, values, culled } = object;
        const instanceCount = culled ? culled.instanceCount : values.instanceCount.ref.value;
        if (instanceCount === 0 || values.uVertexCount.ref.value === 0 || ranges[i].chunkCapacity === 0) continue;
        const sites = values.dSites.ref.value;
        const positions = item.getDataLayer?.(sites ? 'tSite' : 'tPositionGroup');
        if (!positions) continue;
        const uniformSize = values.dSizeType.ref.value === 'uniform';
        const sizes = uniformSize ? positions : item.getDataLayer?.('tSize');
        if (!sizes) continue;
        const segmentLayer = culled ? item.getDataLayer?.('tSegment') : undefined;
        if (culled && !segmentLayer) continue;
        // a clipping layer's flags per sphere (pixel clipping): without its data the impostors draw the object
        const isClipped = hasPixelClip(values);
        const withClipping = isClipped && values.dClipping.ref.value;
        const clipping = withClipping ? item.getDataLayer?.('tClipping') : undefined;
        if (withClipping && !clipping) continue;
        const k = getKernels(object, vis, chunks);
        if (!culled) updateInstances(k, values);

        const c = k.rasterValues;
        ValueCell.update(c.uModelView, Mat4.copy(c.uModelView.ref.value, view.modelView));
        ValueCell.update(
          c.uObjectTransform,
          Mat4.copy(c.uObjectTransform.ref.value, values.uObjectTransform.ref.value),
        );
        ValueCell.update(c.uProjection, ReversedZeroToOne.projection(c.uProjection.ref.value, view.projection));
        ValueCell.update(c.uCameraPlane, Vec4.copy(c.uCameraPlane.ref.value, view.cameraPlane));
        ValueCell.updateIfChanged(c.uLevelSpread, view.lod.spread);
        ValueCell.updateIfChanged(c.uModelScale, view.modelScale);
        ValueCell.update(c.uViewport, Vec2.set(c.uViewport.ref.value, view.width, view.height));
        ValueCell.updateIfChanged(c.uNear, view.near);
        ValueCell.updateIfChanged(c.uInstanceCount, instanceCount);
        ValueCell.updateIfChanged(c.uVertexCount, values.uVertexCount.ref.value);
        const lodLevels = culled ? culled.lodLevels : getUnmergedLevels(values);
        const levelCount = getLevels(lodLevels, values, view);
        ValueCell.update(c.uLevels, Mat4.copy(c.uLevels.ref.value, levels));
        ValueCell.update(c.uLevelCounts, Vec4.copy(c.uLevelCounts.ref.value, levelCounts));
        ValueCell.update(c.uLevelStrides, Vec4.copy(c.uLevelStrides.ref.value, levelStrides));
        ValueCell.updateIfChanged(c.uLevelCount, culled ? culled.levels : levelCount);
        const depthScale = view.lod.depthScale;
        const v = c.uLodView.ref.value;
        const lx = depthScale > 0 ? 1 / depthScale : 0;
        const ly = depthScale > 0 ? 0 : view.lod.pixelSize;
        const lz = lodLevels?.fade ?? 0;
        const lw = culled && (lodLevels?.pixelSize ?? 0) > 0 ? 1 : 0;
        if (v[0] !== lx || v[1] !== ly || v[2] !== lz || v[3] !== lw) {
          ValueCell.update(c.uLodView, Vec4.set(v, lx, ly, lz, lw));
        }
        ValueCell.updateIfChanged(c.uObjectIndex, i);
        ValueCell.updateIfChanged(c.uChunkBase, ranges[i].chunkBase);
        ValueCell.updateIfChanged(c.uChunkCapacity, ranges[i].chunkCapacity);
        // merged objects: their raster regions' instances whole (the culler's split per instance)
        ValueCell.updateIfChanged(c.uMaxRadius, culled ? 1e9 : view.maxRadius);
        const dither = view.dither;
        ValueCell.update(
          c.uDitherOrigin,
          Vec4.set(c.uDitherOrigin.ref.value, dither?.origin[0] ?? 0, dither?.origin[1] ?? 0, dither?.height ?? 0, 0),
        );
        ValueCell.update(
          c.uDitherFrame,
          Vec4.set(
            c.uDitherFrame.ref.value,
            dither?.frameRect[0] ?? 0,
            dither?.frameRect[1] ?? 0,
            dither?.viewOffset[0] ?? 0,
            dither?.viewOffset[1] ?? 0,
          ),
        );
        ValueCell.updateIfChanged(c.uPositionOffset, positions.offset);
        ValueCell.updateIfChanged(c.uSites, sites ? (culled ? 2 : 1) : 0);
        if (sites) {
          ValueCell.update(c.uSiteOrigin, Vec3.copy(c.uSiteOrigin.ref.value, values.uSiteOrigin.ref.value));
          ValueCell.updateIfChanged(c.uSiteScale, values.uSiteScale.ref.value);
        }
        ValueCell.updateIfChanged(c.uSizeOffset, uniformSize ? 0 : sizes.offset);
        ValueCell.updateIfChanged(c.uSizeIndexType, uniformSize ? -1 : values.uSizeIndexType.ref.value);
        ValueCell.updateIfChanged(c.uSize, values.uSize.ref.value);
        ValueCell.updateIfChanged(c.uSizeFactor, values.uSizeFactor.ref.value);
        ValueCell.updateIfChanged(c.positions, positions.buffer);
        ValueCell.updateIfChanged(c.sizes, sizes.buffer);
        ValueCell.updateIfChanged(c.chunks, chunks);
        ValueCell.updateIfChanged(c.vis, vis);
        if (culled) {
          const v = k.chunkValues as Cells<typeof SphereRasterRegionsSchema>;
          ValueCell.updateIfChanged(v.uSegmentCount, culled.segmentCount);
          ValueCell.updateIfChanged(v.uRecordWords, culled.recordWords);
          ValueCell.updateIfChanged(v.uSegmentLevels, culled.levelCount);
          ValueCell.updateIfChanged(v.uSegmentOffset, segmentLayer!.offset);
          ValueCell.updateIfChanged(v.uRecordBase, culled.recordBase);
          ValueCell.updateIfChanged(v.uLeastChunks, culled.leastChunks);
          ValueCell.updateIfChanged(v.records, culled.records);
          ValueCell.updateIfChanged(v.indices, culled.indices);
          ValueCell.updateIfChanged(v.data, culled.data);
          ValueCell.updateIfChanged(v.segmentPage, segmentLayer!.buffer);
          ValueCell.updateIfChanged(c.transforms, culled.data);
        } else {
          const v = k.chunkValues as Cells<typeof SphereRasterCullSchema>;
          ValueCell.update(
            v.uBoundingSphere,
            Vec4.copy(v.uBoundingSphere.ref.value, values.uInvariantBoundingSphere.ref.value),
          );
          ValueCell.updateIfChanged(v.uGroupCount, values.uGroupCount.ref.value);
          setHiZValues(v, view.pyramid, emptyHiZ);
          ValueCell.updateIfChanged(v.uClipObjectCount, getInstanceClipCount(values));
        }
        const clipVersion = getStorageClipVersion(values);
        if (k.clipVersion !== clipVersion) {
          k.clipVersion = clipVersion;
          const data = new Float32Array(Clip.MaxObjectCount * ClipStorageVec4s * 4);
          packStorageClipObjects(values, data);
          k.clipObjects.write(data);
        }
        ValueCell.updateIfChanged(c.uClipObjectCount, getPixelClipCount(values));
        ValueCell.updateIfChanged(c.uClipPrimitive, values.dClipPrimitive.ref.value ? 1 : 0);
        ValueCell.updateIfChanged(c.uSolidInterior, values.dSolidInterior.ref.value ? 1 : 0);
        ValueCell.updateIfChanged(c.uDoubleSided, values.uDoubleSided.ref.value ? 1 : 0);
        ValueCell.update(c.uInvModelView, Mat4.invert(c.uInvModelView.ref.value, view.modelView));
        ValueCell.updateIfChanged(c.uClippingOffset, clipping ? clipping.offset : -1);
        ValueCell.updateIfChanged(c.uClippingInstance, values.uInstanceGranularity.ref.value ? 1 : 0);
        ValueCell.updateIfChanged(c.clipping, clipping ? clipping.buffer : positions.buffer);
        const threads = culled ? culled.levels * instanceCount : instanceCount;
        const raster = getRasterKernels(k, !!view.isBack, isClipped);
        prepared.push({ k, raster, threads, index: i, culled });
        ranges[i].drawn = true;
        Mat4.copy(ranges[i].levels, levels);
        ranges[i].transforms = culled ? culled.data : k.transforms;
      }

      compute.beginComputePass({ label: 'sphere raster' });
      for (const { k, raster, threads, index, culled } of prepared) {
        if (culled) {
          dispatchRegions(k, culled, culled.records);
        } else {
          const { x, y } = getDispatchSize(Math.ceil(threads / 64), 65535);
          k.chunk.dispatch(x, y);
        }
        k.args.dispatch(1);
        dispatchRaster(raster, index);
      }
      compute.endComputePass();
      const drawnObjects = objects.slice();
      // a frame's backs take turns with its fronts: a kind of their own, or neither's counts were ever read
      const kind = getCullKind(view.lod, !view.isBack);
      offerCounts = () => offerChunkCounts(kind, drawnObjects, wanted, capacities);
      if (!twoPhase) {
        // a view culled before (not again): its second phase's records still the culler's, drawn by its impostors
        // outside the raster's regions; inside them the raster's, as `second` draws them
        drawSecond();
        offerCounts();
      }
      return { ranges, chunks };
    },
    second: () => {
      drawSecond();
      offerCounts?.();
    },
    skipSecond: () => offerCounts?.(),
    release: (itemId) => {
      for (const key of [`${itemId}`, `${itemId}:merged`]) {
        const k = kernels.get(key);
        if (k) destroyKernels(k);
        kernels.delete(key);
        chunkCapacities.delete(key);
        chunkDispatches.delete(key);
      }
    },
    destroy: () => {
      for (const k of kernels.values()) destroyKernels(k);
      kernels.clear();
      chunkReads.destroy();
      emptyHiZ.destroy();
      counter?.destroy();
      args?.destroy();
      prefixSum?.destroy();
    },
  };
}
