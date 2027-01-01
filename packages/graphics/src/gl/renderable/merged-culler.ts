/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { ClassCount } from '../drawn-levels.js';
import { getLodDistances } from '../lod-range.js';
import { Clip } from '@molstar/core/util/clip';
import {
  ClipStorageVec4s,
  createCullClipVersion,
  getCullClipCount,
  getInstanceClipCount,
  packStorageClipObjects,
} from '../clip-storage.js';
import { ValueCell } from '@molstar/core/util';
import { isDebugMode } from '@molstar/core/util/debug';
import { Mat4 } from '@molstar/core/math/linear-algebra/3d/mat4';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { Vec4 } from '@molstar/core/math/linear-algebra/3d/vec4';
import { Frustum3D } from '@molstar/core/math/geometry/primitives/frustum3d';
import { Plane3D } from '@molstar/core/math/geometry/primitives/plane3d';
import { Sphere3D } from '@molstar/core/math/geometry/primitives/sphere3d';
import type { ComputeContext, ComputeKernel, KernelRequest, StorageBuffer } from '../compute.js';
import {
  CellCullKernel,
  CellCullSchema,
  CullArgsKernel,
  CullArgsSchema,
  InstanceCopyKernel,
  InstanceCopySchema,
  CullSegmentFloats,
  MaxCullLevels,
  type OcclusionPyramid,
  createEmptyHiZ,
  getIsoClass,
  getIsoClassTriangles,
  getNearestDistances,
  IsoClasses,
  AutoItemClass,
  getItemClassSizes,
  getWorkgroupSegments,
  createHiZValues,
  setHiZValues,
} from '../compute/cell-cull.js';
import { createInstanceGroups, InstanceGroupKernels } from '../compute/instance-groups.js';
import { StoreClasses } from '../compute/paged-stages.js';
import { getDispatchSize } from '../compute/prefix-sum.js';
import {
  createSceneCellBuilder,
  getCellClasses,
  getSceneGrid,
  PlacedCells,
  type SceneCellBuilder,
  SceneCellKernels,
  type SceneGrid,
} from '../compute/scene-cells.js';
import { type CulledPoseExpander, CulledPosesKernels, createCulledPoseExpander } from '../compute/culled-poses.js';
import { createU32RunWriter, type U32RunWriter, U32RunsKernels } from '../compute/u32-runs.js';
import { createPoseHolder, type PoseHolder } from '../compute/pose-sets.js';
import { createCulledAgainst } from '../compute/culled-against.js';
import { createViewRest } from '../compute/view-rest.js';
import { createCullReads, type CullKind, getCullKind, type ReadRange } from '../compute/latest-reads.js';
import { IndirectRecordBytes, type MultiDrawBaseData } from '../render-item.js';
import { getGhostLevel, getItemListPattern, getPatternDrawCount, type ItemIndexPattern } from '../quad-indices.js';
import type { GraphicsResources } from '../context.js';
import { hasSolidInteriorCaps } from '../draw-table.js';
import {
  type CullBatch,
  getLevelSpreadLeast,
  getLevelSpreadMost,
  type LodLevelsValue,
  getGhostLevels,
  GhostFarLevel,
  GhostNearLevel,
  hasFarLevel,
  LodView,
  LodWholeCount,
  hasLevelBandByPart,
  type InstanceCut,
} from '../renderable.js';
import type { CulledValues } from './culled-schema.js';
import { type Merged, type MergeRecord, type MergedSegments } from './merged.js';
import { getObjectTransforms, getTransformParts, hasInstanceCells, type TransformValues } from '../transform-parts.js';
import {
  CulledData,
  type CulledDataLayout,
  CulledSegmentVec4s,
  getCulledSegmentData,
  getCulledSegmentViews,
  writeCulledSegmentRow,
} from '../culled-data.js';
import { getStageClassOf } from './paged-stage-rows.js';
import { type DrawnBoundsValues, getDrawnBoundingSphere } from './util.js';
import type { InstanceGrid } from '@molstar/core/math/geometry/instance-grid';
import { InstanceTransforms } from '@molstar/core/math/geometry/instance-transforms';
import { SerialInstances } from '../serial-instances.js';
import { SortedArray } from '@molstar/core/data/int/sorted-array';

/**
 * How often cullers split their cells (`layouts`), moved them as their grids moved (`moves`), built them again for
 * changed poses alone (`poses`), dispatched a kernel in more than one row of workgroups (`rows`) and had an instance
 * without room in its level's region (`grown`), and the classes of surfaces or items, a level each, the last layout by
 * class drew with (`classes`): for tests
 */
export const MergedCullerCounts = { layouts: 0, moves: 0, rows: 0, poses: 0, levels: 0, grown: 0, classes: 0 };
/**
 * The workgroups per dimension the kernels' dispatches go up to before a further row (`getDispatchSize`): WebGPU's
 * guaranteed limit; the instances `writeCulledData` writes at a time; the instances a
 * scene cell holds on average (`getSceneGrid`: the cells cost a thread each, an instance in a culled cell skips its
 * own test; every instance of a drawn cell is tested again, its sphere and the pyramid, so the cells' size decides the
 * work skipped, not what is drawn); the instances from which on they are tested by groups before each is
 * (`instance-groups.ts`); the share of its list's copies, one in so many, an object has at least to hold its
 * cells with the poses (`placeCells`); whether small surfaces and items are drawn by class (`IsoClasses`, `getItemClassSizes`); the slots of an object's
 * regions from which on those of its levels but the coarsest are smaller than their instances (`RegionRoom`), and the
 * least slots of those; whether objects of the same poses hold them once (`pose-sets.ts`); whether the copies cut have
 * regions of their own (`MergedCuller.getCutLists`), and the slots up to which such a region is as large as the one it
 * is of (`getCutRoom`). Tests lower them to split small dispatches and writes, to make many cells and small regions, and
 * draw without classes, without cut regions or with poses of their own to compare
 */
export const MergedCullerLimits = {
  maxWorkgroupsPerDimension: 65535,
  dataBlockInstances: 1 << 18,
  sceneCellInstances: 32,
  groupedInstances: 3 << 20,
  sharedCellsShare: 4,
  isoClasses: true,
  regionSlots: 1 << 22,
  regionLeast: 256,
  sharePoses: true,
  cutRegions: true,
  cutLeast: 256,
};

/**
 * The room of a level's region where not all its instances' (`MergedCullerLimits.regionSlots`): at least
 * `MergedCullerLimits.regionLeast` slots and a `share`th of its instances, `grow` times the most a cull read back
 * needed; a level's regions laid out in `spare` times their slots (those of one class or another as levels are made).
 * Why so few: of 31 M copies of a cell a view draws under 2 M, most at the coarsest level
 */
const RegionRoom = { share: 16, grow: 1.5, spare: 1.25 };
/**
 * The room of a cut region: this share of its region's, all of a small one's (`MergedCullerLimits.cutLeast`). Why not
 * grown: a surface cuts few of many copies (of n in a block about 2 n^(2/3)), and short of room the caps draw all the
 * copies of the region, slower but the same picture
 */
const CutRegionShare = 1 / 8;
const getCutRoom = (room: number) =>
  Math.max(Math.min(room, MergedCullerLimits.cutLeast), Math.ceil(room * CutRegionShare));

/** `kernel` over `n` items, in rows of workgroups past the per-dimension limit (the kernels linearize the id) */
function dispatchItems(kernel: ComputeKernel, n: number) {
  const { x, y } = getDispatchSize(
    Math.ceil(n / CellCullKernel.workgroupSize[0]),
    MergedCullerLimits.maxWorkgroupsPerDimension,
  );
  if (y > 1) MergedCullerCounts.rows += 1;
  kernel.dispatch(x, y);
}
const IdentityPlacement = Mat4.identity();
const moveScratch = Mat4();

/**
 * GPU culling of a merged render object by the cells of its members' instance grids: per
 * frame (`dispatch`, before the passes) the cells tested and the indices of the drawn ones' instances
 * written into regions (`sCulledIndices`), a region per level and segment, drawn by an indirect record per level and
 * segment (`getLists`); the culled programs read each instance's data by what they hold (`CulledSchema`, `CulledData`).
 * Members without a grid are a cell of all their instances. The indices end with all instances in their own order
 * (`identityBase`): views not culled on the GPU (a scaled model, another view of the frame) draw the CPU culling's
 * lists shifted to it. A large object's regions have room for every instance at the coarsest level alone
 * (`CulledRegionAnyLevel`): a full one's instances are drawn coarser till it has grown
 */
export interface MergedCuller {
  /**
   * a page store's culler (`merged-paged-culler.ts`): its instances composed on the GPU alone, views not culled there
   * drawing none
   */
  readonly paged?: boolean;
  /** the kernels it dispatches, compiled ahead by preparing (`Renderer.collect`) */
  readonly kernels: readonly KernelRequest[];
  /** what the culled programs read (`CulledSchema`), bound in place of the instanced attributes */
  readonly values: CulledValues;
  /** the first instance of the identity region: past the regions' buffer's end (no memory), or an order's buffer's first */
  readonly identityBase: number;
  /**
   * by segment what the slots of its instances are above their numbers (u32, wrapping: `CulledData`), what draws of the
   * identity region add to them; none: the same, or an order's (its buffer holds slots)
   */
  readonly slotDeltas?: Uint32Array;
  /** advances as `slotDeltas` changes: draws made by them no longer hold */
  readonly slotsVersion?: number;
  /** by the slot of an instance (what the regions hold) its segment, as they are now; none: the slots are the instances' numbers */
  readonly getSegmentOfSlot?: () => ((slot: number) => number) | undefined;
  /**
   * The identity region's instances in `order` (slot `k` instance `order[k]`, all instances once), in place of their
   * own: the CPU culling's lists then ranges of that order (members' grids built after the data, in its order); none:
   * their own order again. Kept through layouts of the same instance count, written where the layout is current
   */
  setIdentityOrder: (order: Uint32Array | undefined) => void;
  /** before a draw: of the regions' lists (`getLists`), or of the CPU culling's by the identity region (an order's buffer) */
  bindRegions?: (regions: boolean) => void;
  /**
   * after the merged values synced: the cells, records and instances written where they changed; `observedOnly`: only
   * observed cells changed (`Renderable.update`), the layout's key read only where the merged values' `cullVersion` moved
   */
  sync: (observedOnly?: boolean) => void;
  /** advanced by `sync` where the layout or the instances changed, and by a dispatch where the clip objects did */
  readonly dataVersion: number;
  /** the groups of instances the last phase looked at (`instance-groups.ts`), none without: for tests */
  readCulledGroups?: () => Promise<number | undefined>;
  /** whether the kernels are ready (compiled), their compile started where not (tracked as pending work) */
  areKernelsReady: () => boolean;
  /**
   * culls with the planes, the levels' ranges for `lod`, and the occlusion of `pyramid` where given (the previous
   * frame's); false where the kernels
   * are not ready yet (compiling in the background); with `batch` the clear and the dispatches recorded there
   */
  dispatch: (
    cameraPlane: Plane3D,
    frustum: Frustum3D,
    lod: LodView,
    pyramid?: OcclusionPyramid,
    raster?: MergedRasterParams,
    batch?: CullBatch,
    /** the ghost of what the clip objects remove too, into a region of its own (`getGhostLists`) */
    ghost?: boolean,
    /** the view culled in two phases (Hi-Z on): a pyramid to come where `pyramid` is none yet (`Renderable.prepareCull`) */
    twoPhase?: boolean,
    /**
     * the view's whatever the object (the raster's split and the ghost before the object's own conditions): what a
     * cull shared by several objects is of (a page store's); no `ghost`: as the last cull had it (another view of a
     * frame, `Renderable.prepareCullView`)
     */
    shared?: { readonly raster?: MergedRasterParams; readonly ghost?: boolean },
    /**
     * the kind of the view, none: by `shared` and `lod` (`getCullKind`): what its cull counted taken in by it; one but a
     * frame's is not told its owner (`paged.wants`) but by `whenTold`
     */
    kind?: CullKind,
  ) => boolean;
  /** a page store's: `Renderable.cutsCopies` */
  readonly cutsCopies?: (cut: InstanceCut) => boolean;
  /**
   * The view its lists are of (`LodView.version`), 0: none. The last `dispatch`'s while what that read is the same: the
   * object's data, its clip objects, its transient transform; of a page store's object also while the cull it shares
   * with others is of that view. Drawn by in that view alone, dispatched again before another or none is
   */
  readonly view: number;
  /**
   * a page store's: the records of its last cull (a primed view's, `Renderer.primeView`) read back and told its owner
   * (`paged.wants`), not by a cull after it as a frame's; settles once done: whether they were told (not where read of other segments); none: told already
   */
  whenTold?: () => Promise<boolean> | undefined;
  /** the records of its last cull as not told (`whenTold` tells them again) */
  forgetTold?: () => void;
  /**
   * the segments' nearest instances the last cull drew (`MergedWants.drawn`): `version` another with each cull; `range`
   * what holds them, both its phases', until the next cull, `getDistances` of what is read there their distances by
   * segment (Infinity: none drawn; `InstanceCopySchema.nearest`)
   */
  readonly nearest?: {
    readonly version: number;
    readonly range: ReadRange;
    getDistances(data: ArrayBuffer): Float32Array;
  };
  /** whether the last `dispatch` culled the ghost */
  readonly ghostDispatched: boolean;
  /**
   * the ghost's list (`Renderer.renderClipGhost`): its region at the coarsest level, at every distance (the uniforms of
   * the CPU culling's coarsest level list, `levels`, but its range)
   */
  getGhostLists: (levels: readonly MultiDrawBaseData[]) => MultiDrawBaseData[];
  /** whether `dispatchSecond` is to run for the last `dispatch`: it culled anew, against a pyramid */
  readonly secondPending: boolean;
  /**
   * The second phase of the last `dispatch` (no pass open): the instances it left out tested against `pyramid`, of the
   * frame's depth so far with the frame's camera, those visible for `getSecondLists`; what the first drew stays hidden
   * or not as it is, its depth part of the frame's, so what this leaves out is hidden in the finished frame. Afterwards
   * `getLists` draw both. No pyramid: nothing, the frame stays as the first phase left it. `batch` as `dispatch`'s
   */
  dispatchSecond: (pyramid: OcclusionPyramid | undefined, batch?: CullBatch) => boolean;
  /** whether `dispatchSecond` ran for the last `dispatch` */
  readonly secondDispatched: boolean;
  /** `getLists` for the instances of the second phase alone */
  getSecondLists: (levels: readonly MultiDrawBaseData[], withRaster?: boolean) => MultiDrawBaseData[];
  /** per level its indirect list, with the uniforms of the level lists of the CPU culling (`levels`) */
  getLists: (levels: readonly MultiDrawBaseData[], withRaster?: boolean) => MultiDrawBaseData[];
  /**
   * `getLists` for the instances that the near plane or a clip object may cut, `second` those of the second phase alone
   * (what a solid interior's caps draw); undefined where they are not told apart
   */
  getCutLists?: (levels: readonly MultiDrawBaseData[], second?: boolean) => MultiDrawBaseData[] | undefined;
  /** the instances (as the regions hold them, `CulledRegionAnyLevel`) the records of `list` draw, where it is one of classes */
  getClassIndices?: (list: MultiDrawBaseData) => StorageBuffer | undefined;
  /** the first phase's instances the records of `list` draw, by segment, where it is one of classes counted so */
  getClassCounts?: (list: MultiDrawBaseData) => { counts: StorageBuffer; of: ClassCount[] } | undefined;
  /**
   * what the sphere raster draws from (`sphere-raster.ts`): the instances of the raster regions of the last `dispatch`;
   * undefined where it had no raster parameters
   */
  getRasterInput: () => MergedRasterInput | undefined;
  /** whether the lists draw only the records with instances (`compactRecords`) */
  readonly recordsCompact: boolean;
  /** advances where the records the lists draw changed: recordings of them no longer hold */
  readonly recordsVersion: number;
  destroy: () => void;
}

/**
 * The compacted instances of a dispatch for kernels drawing them (the sphere raster): a region per level and segment,
 * its count, vertex count and first vertex in `records` (the indirect records, level-major: `j * segmentCount + s`)
 */
export interface MergedRasterInput {
  /** the regions' instance indices (`sCulledIndices`) */
  readonly indices: StorageBuffer;
  /** the instances' data (`CulledData`), read by them */
  readonly data: StorageBuffer;
  readonly records: StorageBuffer;
  /** the second phase's records (`MergedCuller.dispatchSecond`, which may grow them: read after it), as `records` */
  readonly secondRecords: StorageBuffer;
  /** whether the second phase ran for this dispatch */
  readonly secondDispatched: boolean;
  /** u32 words a record (the first instance its last) */
  readonly recordWords: number;
  /** the levels' lists (at least 1), the levels of the first member (0 without) */
  readonly levels: number;
  readonly levelCount: number;
  readonly lodLevels: LodLevelsValue | undefined;
  readonly instanceCount: number;
  readonly segmentCount: number;
  /** chunks of 64 spheres of all regions full (each segment's instances at each level) */
  readonly chunkCapacity: number;
  /**
   * chunks of every instance once, at the coarsest level its segment has spheres at (a page store's: of those its
   * slots hold at most)
   */
  readonly leastChunks: number;
  /** advances with each dispatch: what the regions hold changed */
  readonly dispatchVersion: number;
  /** the raster regions' first record (after the levels' regions; a record's first slot its last word) */
  readonly recordBase: number;
}

/**
 * The chunks an instance of segment `s` takes at the least, by the records of `levels` levels (`MergedRasterInput`): its
 * coarsest level's that has any (an object may have fewer levels than its store's others): what the kernel
 * draws an instance by that finds no room for its own level's (`sphere-raster-regions`)
 */
export function getLeastChunks(
  records: Uint32Array,
  words: number,
  s: number,
  segmentCount: number,
  levels: number,
): number {
  for (let j = levels - 1; j >= 0; --j) {
    const count = records[(j * segmentCount + s) * words];
    if (count > 0) return Math.ceil(count / 6 / 64);
  }
  return 0;
}

/**
 * The chunks the instances of at most `slots` slots take at the least: `instances` by the chunks one takes, those of
 * most chunks first (which ones the slots hold is the cull's)
 */
export function getLeastChunksOfSlots(instances: ReadonlyMap<number, number>, slots: number) {
  let chunks = 0;
  for (const c of [...instances.keys()].sort((a, b) => b - a)) {
    const n = Math.min(instances.get(c)!, slots);
    chunks += n * c;
    slots -= n;
  }
  return chunks;
}

/**
 * The sphere raster's split of a dispatch (the split per instance): instances whose largest
 * sphere is at most `radius` pixels at their nearest point, in front of the `near` plane, go into raster regions after
 * the levels' (`MergedRasterInput`); the impostors draw the rest (`getLists` without them)
 */
export interface MergedRasterParams {
  readonly radius: number;
  /**
   * the projection's focal scale times half the viewport: perspective pixels per Å of radius over the distance,
   * orthographic (`ortho`) pixels per Å of radius (times the camera's scale)
   */
  readonly scale: number;
  readonly near: number;
  /** an orthographic view: a sphere's size on screen the same at every distance */
  readonly ortho: boolean;
  /**
   * the plane the `near` test is by (the camera's own, unscaled), where not the cull's camera plane: a frozen one's
   * (`freezeLevels`) is not what the raster draws by
   */
  readonly plane?: Plane3D;
}

/**
 * Whether a sphere at distance `d` of radius `r` may hold instances at the level from `min` to `max`, over their
 * spread `spread` (`LodView.spread`: the kernels' level by an instance's distance times its factor): the CPU's predictions of the
 * records, a record left out where a kernel writes an instance a hole
 */
export function mayReachLevel(d: number, r: number, min: number, max: number, spread: number) {
  return !((d + r) * getLevelSpreadMost(spread) < min || (d - r) * getLevelSpreadLeast(spread) > max);
}

/** Whether `v` (a plane's vec4) is `plane` */
export function isSamePlane(v: Vec4, plane: Plane3D) {
  const n = plane.normal;
  return v[0] === n[0] && v[1] === n[1] && v[2] === n[2] && v[3] === plane.constant;
}

/** `cell` set to `plane` (the raster's near test's, `MergedRasterParams.plane`) where it differs */
export function setRasterPlane(cell: ValueCell<Vec4>, plane: Plane3D) {
  if (isSamePlane(cell.ref.value, plane)) return;
  ValueCell.update(cell, Vec4.set(cell.ref.value, plane.normal[0], plane.normal[1], plane.normal[2], plane.constant));
}

/**
 * Whether the raster draws a sphere of radius `r` at distance `d` from the camera plane (`MergedRasterParams`), its
 * near test aside: at most `radius` pixels in half size, by the tangents from the eye (perspective) or by its radius
 * (orthographic); the kernels' `rasterized` alike
 */
export function isRasterSize(raster: MergedRasterParams, r: number, d: number) {
  return r * raster.scale <= raster.radius * (raster.ortho ? 1 : Math.sqrt(Math.max(d * d - r * r, 0)));
}

/** The culling's kernels, the same for every object: prepared once a culler is created, or by `Canvas3D.precompile` */
export const MergedCullKernels: readonly KernelRequest[] = [
  { code: CellCullKernel, schema: CellCullSchema },
  { code: InstanceCopyKernel, schema: InstanceCopySchema },
  { code: CullArgsKernel, schema: CullArgsSchema },
  ...InstanceGroupKernels,
  ...SceneCellKernels,
  ...CulledPosesKernels,
  ...U32RunsKernels,
];

/**
 * `layout` (`getDataLayout`) into `data`, grown where it is too small: written a block at a time, not composed into one
 * array first (millions of instances); the poses' slots expanded on the GPU (`expander`), and the words that are runs
 * (`CulledDataLayout.runs`: slot words, `aInstance`, segment indices) written there (`runWriter`), submitted before
 */
function writeCulledData(
  layout: CulledDataLayout,
  data: ValueCell<StorageBuffer>,
  ensure: (cell: ValueCell<StorageBuffer>, bytes: number) => void,
  expander: CulledPoseExpander,
  runWriter: U32RunWriter,
  /** the poses changed alone (`isPosesChange`): their slots written, the rest of the data as it is */
  posesOnly = false,
  /** whether the data as it is holds no slot words nor `aInstance` (`CulledDataLayout.serial`) */
  wasSerial = false,
) {
  ensure(data, layout.vec4s * 16);
  const buffer = data.ref.value;
  // laid out otherwise (a matrix that is no similarity): all of it
  if (!posesOnly || layout.serial !== wasSerial) {
    layout.write((d, o) => buffer.write(d, o), { poses: false, runs: false });
    runWriter.write(buffer, layout.runs, dispatchItems);
  }
  expander.expand(layout, buffer, dispatchItems);
}

/**
 * The transforms of `values` (`n` instances) by their encoding (`getTransformParts`: rows of matrices, or poses read
 * by index), `aInstance`, each instance's segment and each segment's row (`rows`: `getCulledSegmentData`) as `CulledData`
 */
function getDataLayout(
  values: TransformValues & { readonly aInstance: ValueCell<unknown> },
  segments: MergedSegments,
  rows: Float32Array,
  n: number,
) {
  return CulledData.layout(
    getTransformParts(values, n),
    SerialInstances.getOrder(values.aInstance),
    segments,
    rows,
    n,
    MergedCullerLimits.dataBlockInstances,
  );
}

/** Whether the poses of `layout` are each all instances of a segment, in the segments' order (those without left out) */
function isBySegment({ poseSlots }: CulledDataLayout, { count, instanceBases, instanceCounts }: MergedSegments) {
  let k = 0;
  for (let s = 0; s < count; ++s) {
    if (instanceCounts[s] === 0) continue;
    const p = poseSlots[k++];
    if (!p || p.base !== 2 * instanceBases[s] || p.ids !== instanceCounts[s]) return false;
  }
  return k === poseSlots.length;
}

/** the byte offset of the rows in a holder's data (`PoseHolder.data`): after the header */
const HeldRowsOffset = 16;
/** rows this near written by one write (`writeRows`): a write costs about as much as their bytes */
const NearRows = 32;
const EmptyInt = new Int32Array(0);
const EmptyUint = new Uint32Array(0);

export function createMergedCuller(
  compute: ComputeContext,
  /** for a texture bound while there is no pyramid */
  resources: GraphicsResources,
  merged: Merged,
  members: readonly MergeRecord[],
  indexed: boolean,
  /**
   * items drawn by the shared indices of their pattern (no elements): an indexed record's first index 0, its base
   * vertex its segment's first item's (`ItemIndexPattern`), so the indices cover the largest segment's items alone
   */
  items?: ItemIndexPattern,
  /**
   * items with levels by patterns (`ItemLevelsSchema`): counted as `items`, a record's indices those of the pattern
   * it is drawn by (`patterns`, from `level` on by the levels of the distance, `getItemListPattern`: the draw binds a
   * level's own)
   */
  itemLevels?: { readonly patterns: readonly ItemIndexPattern[]; readonly level: ValueCell<number> },
): MergedCuller {
  const { values, segments } = merged;
  const getItemLevel = () =>
    itemLevels ? Math.max(0, Math.min(itemLevels.patterns.length - 1, Math.round(itemLevels.level.ref.value))) : 0;
  /**
   * the members' cells the layout reads, resolved once into objects of one shape: a member's values object's named
   * reads are slow (thousands of members a layout, `getSegmentData`, `layoutRegions`, `layoutCells`)
   */
  const layoutCellsOf = members.map((m, i) => ({
    // what the segment draws (an arena surface's count read back)
    drawCount: merged.drawnCounts[i],
    // as the object's buffers hold them (`Merged.lodLevels`): a member's own are ahead of them while it updates
    lodLevels: (merged.lodLevels[i] ?? m.lodLevels) as ValueCell<LodLevelsValue> | undefined,
    invariantBoundingSphere: m.invariantBoundingSphere as ValueCell<Sphere3D>,
    boundingSphere: m.boundingSphere as ValueCell<Sphere3D>,
    padding: (m as { padding?: ValueCell<number> }).padding,
    instanceCellSize: m.instanceCellSize as ValueCell<number>,
  }));
  /** segment `s`'s first slot in a region (`MergedSegments.regionBases`, its data's first without) */
  const regionBaseOf = (s: number) => (segments.regionBases ?? segments.instanceBases)[s];
  const stride = indexed ? IndirectRecordBytes.indexed : IndirectRecordBytes.vertex;
  const words = stride / 4;

  const createBuffer = (bytes: number, label: string) => compute.createBuffer(Math.max(16, bytes), label);
  const buffer = (label: string) => ValueCell.create(createBuffer(16, label));
  const instanceCells = buffer('culled instance cells');
  /** whether `instanceCells` are those held with the poses (`PoseHolder.holdCells`), by slot, not its own by instance */
  let hasSharedCells = false;
  const segmentData = buffer('culled segment data');
  const cellSpheres = buffer('culled cell spheres');
  const cellLevels = buffer('culled cell levels');
  const counters = buffer('culled counters');
  const args = buffer('culled draw arguments');
  const secondArgs = buffer('culled draw arguments, second phase');
  /** the regions' instance indices */
  const indices = buffer('culled instance indices');
  /** what the draws read theirs from: the regions', or an order set (`setIdentityOrder`) */
  const drawnIndices = ValueCell.create(indices.ref.value);
  /** per segment its nearest instance drawn, where told by (`MergedCuller.nearest`) */
  const nearest = buffer('culled nearest instances');
  const tellsNearest = !!merged.wants?.drawn;
  /** the instances' data (`CulledData`) the indices index */
  const data = buffer('culled instance data');
  /**
   * small surfaces drawn by class (`IsoClasses`), where a member's levels are surfaces of their own and their copies are
   * told apart from the draws (`MergedWants.drawn`): thousands of models, each a few small levels
   */
  const isoIndices = (values as { isoIndices?: ValueCell<StorageBuffer> }).isoIndices;
  const hasIsoClasses = MergedCullerLimits.isoClasses && indexed && tellsNearest && !!isoIndices;
  /**
   * items drawn by class too, quads (spheres, cylinders, points) and tubes (their points), in an object of `AutoItemClass` members
   * on, as on the page store (`particle-store.md` §2): a class's items one indexed draw by the shared indices (a
   * level's pattern's) from item 0, a copy's member's items from its first (`segmentClassItems`), those past its count
   * not drawn
   */
  const isTubes = !!items && !!itemLevels && items.name.startsWith('tube');
  const hasItemClasses =
    MergedCullerLimits.isoClasses &&
    indexed &&
    !hasIsoClasses &&
    !!items &&
    ((!itemLevels && items.name === 'quad') || isTubes) &&
    members.length >= AutoItemClass.members;
  const hasClasses = hasIsoClasses || hasItemClasses;
  /** the classes a level at most: its records and regions so many */
  const levelClasses = hasItemClasses ? StoreClasses : IsoClasses.length;
  /** a class record's bytes: a surface's `drawIndirect`, items' `drawIndexedIndirect` */
  const classStride = hasItemClasses ? IndirectRecordBytes.indexed : IndirectRecordBytes.vertex;
  const wordsOfClass = classStride / 4;
  /** the items of the classes of items (`getItemClassSizes`), up to its largest member's as laid out (`layoutRegions`) */
  let itemClassSizes: readonly number[] = [];
  const culledValues: CulledValues = {
    sCulledIndices: drawnIndices,
    sCulledData: data,
    dCulled: ValueCell.create(true),
    dCulledPaged: ValueCell.create(false),
    dLevelBand: ValueCell.create(false),
    // no copies: not read (`dCopyMarkers`, `dCopyLayers`)
    sCopyMarkers: data,
    dCopyMarkers: ValueCell.create(false),
    sCopyLayers: data,
    dCopyLayers: ValueCell.create(false),
    dIsoClasses: ValueCell.create(hasIsoClasses),
    dItemClasses: ValueCell.create(hasItemClasses),
    sIsoClassTriangles: hasIsoClasses ? isoIndices : data,
    uIsoClass: ValueCell.create(0),
  };

  const levelCountCell = ValueCell.create(0);
  const levelRangesCell = ValueCell.create(0);
  const cellValues = {
    uPlane0: ValueCell.create(Vec4()),
    uPlane1: ValueCell.create(Vec4()),
    uPlane2: ValueCell.create(Vec4()),
    uPlane3: ValueCell.create(Vec4()),
    uPlane4: ValueCell.create(Vec4()),
    uPlane5: ValueCell.create(Vec4()),
    uCameraPlane: ValueCell.create(Vec4()),
    uLodRange: ValueCell.create(Vec4()),
    uLevels: ValueCell.create(Mat4()),
    uLevels2: ValueCell.create(Mat4()),
    uLevelCount: levelCountCell,
    uLevelRanges: levelRangesCell,
    uLevelSpread: ValueCell.create(0),
    uCellCount: ValueCell.create(0),
    ...createHiZValues(createEmptyHiZ(resources)),
    uClipObjectCount: ValueCell.create(0),
    uClipBase: ValueCell.create(0),
    uObjectTransform: ValueCell.create(Mat4.identity()),
    uObjectScale: ValueCell.create(1),
    uGhostRegion: ValueCell.create(0),
    segmentData,
    cellSpheres,
    cellLevels,
  };
  const emptyHiZ = cellValues.tHiZ.ref.value;
  // the sphere tests' uniforms shared with the cells' kernel (the same cells, set once per dispatch)
  const { uCellCount: _, cellSpheres: __, cellLevels: ___, ...sphereTestValues } = cellValues;
  const uPhase = ValueCell.create(0);
  const groups = createInstanceGroups(compute, { ...sphereTestValues, uPhase });
  const copyValues = {
    ...sphereTestValues,
    ...groups.values,
    uInstanceCount: ValueCell.create(0),
    uSegmentCount: ValueCell.create(0),
    uWorkgroupBase: ValueCell.create(0),
    uLodView: ValueCell.create(Vec4()),
    uRasterRadius: ValueCell.create(0),
    uRasterScale: ValueCell.create(0),
    uRasterNear: ValueCell.create(0),
    uRasterPlane: ValueCell.create(Vec4()),
    uRasterOrtho: ValueCell.create(0),
    uRasterLevels: ValueCell.create(0),
    uClipInstance: ValueCell.create(0),
    uPhase,
    uSharedCells: ValueCell.create(0),
    uDrawnBit: ValueCell.create(31),
    instanceCells,
    cellLevels,
    counters,
    indices,
    data,
    uTargetBase: ValueCell.create(0),
    uCapacityBase: ValueCell.create(0),
    uCutBase: ValueCell.create(0),
    uCutCounters: ValueCell.create(0),
    uGhostStart: ValueCell.create(0),
    uGhostFar: ValueCell.create(0),
    uNearest: ValueCell.create(tellsNearest ? 1 : 0),
    nearest,
  };
  const argsValues = {
    uRecordCount: ValueCell.create(0),
    uRecordWords: ValueCell.create(words),
    uClassBase: ValueCell.create(0),
    uClassWords: ValueCell.create(wordsOfClass),
    uPhase,
    uCapacityBase: copyValues.uCapacityBase,
    uCutBase: copyValues.uCutBase,
    uCutWords: ValueCell.create(0),
    segmentData,
    counters,
    args,
    second: secondArgs,
  };
  let kernels: ComputeKernel[] | undefined;
  let cellBuilder: SceneCellBuilder | undefined;
  /** created at the first instances' data (its kernel at once: the data complete before the first draw) */
  let poseExpander: CulledPoseExpander | undefined;
  /** created with the first instances' data or identity region, as `poseExpander` */
  let runWriter: U32RunWriter | undefined;
  let preparing = false;
  const getKernels = () => {
    if (kernels) return true;
    if (!compute.hasKernels(MergedCullKernels)) {
      if (!preparing) {
        preparing = true;
        compute.prepareKernels(MergedCullKernels).finally(() => (preparing = false));
      }
      return false;
    }
    kernels = [
      compute.createKernel(CellCullKernel, CellCullSchema, cellValues),
      compute.createKernel(InstanceCopyKernel, InstanceCopySchema, copyValues),
      compute.createKernel(CullArgsKernel, CullArgsSchema, argsValues),
    ];
    cellBuilder = createSceneCellBuilder(compute);
    return true;
  };

  /** replaces the buffer of `cell` by one of at least `bytes` where it is smaller, named as it */
  const ensure = (cell: ValueCell<StorageBuffer>, bytes: number) => {
    if (cell.ref.value.byteLength >= bytes) return;
    const { label = 'merged culling' } = cell.ref.value;
    cell.ref.value.destroy();
    ValueCell.update(cell, createBuffer(bytes, label));
  };

  let instanceCount = 0;
  let segmentCount = 0;
  let cellCount = 0;
  let levelCount = 0;
  /** the slots of the regions laid out */
  let regionSlots = 0;
  /** per region its first slot */
  let regionStarts = new Uint32Array(0);
  /** whether the levels' and the raster's regions but the coarsest are smaller than their instances (`isPacked`) */
  let packed = false;
  /** per counter its region's slots, where `packed` (`uCapacityBase`) */
  let capacities = new Uint32Array(0);
  /** advanced as they are laid out, all or a level's */
  let roomsVersion = 0;
  /** per level, then per raster region, the slots its region may take up, where `packed` */
  let levelRooms = new Uint32Array(0);
  /**
   * per level and segment, then per level and class, then per raster region and segment, the most instances a cull
   * read back had (`offerCounts`)
   */
  let needed = new Uint32Array(0);
  /** regions to be laid out again at the next dispatch (`offerCounts`) */
  let growPending = false;
  let chunkCapacity = 0;
  /** whether the layout has raster regions (from the first dispatch with raster parameters on) */
  let rasterRegions = false;
  /** whether the layout has the ghost's region, the last (from the first dispatch with the ghost on) */
  let ghostRegion = false;
  let ghostDispatched = false;
  /** whether the layout has the cut copies' regions, after all others (`wantsCut`) */
  let cutRegions = false;
  /** per level the first slot of its cut regions and the slots they may take up */
  let cutStarts = new Uint32Array(0);
  let cutRooms = new Uint32Array(0);
  /** per record its cut region's first slot and slots (`uCutBase`) */
  let cutTable = new Uint32Array(0);
  /** the bytes of the records, without the cut copies' after them, as many */
  let argsBytes = 0;
  /** the regions of the layout: the levels', the raster's, the ghost's */
  let regionCount = 1;
  /** the records: a region's each a segment, then the classes' each level (`IsoClasses`) */
  let recordCount = 0;
  /** per level and segment the class it is drawn by, -1 its own record (`layoutClasses`); none without classes */
  let segmentClasses = new Int8Array(0);
  /** per level and class whether a segment is of it */
  let usedClasses = new Uint8Array(0);
  /** the classes laid out again since the lists' records were set */
  let classesChanged = false;
  /** the ghost's (first) region, 0 for none */
  let ghostIndex = 0;
  /** whether the ghost has a second region: the copies at their member's far level (`getGhostLevels`) */
  let ghostFar = false;
  const isGhostFar = () => ghostRegion && levelCount > 1 && hasFarLevel(merged.cullLevels()?.ref.value);
  /** the ghost's list (`getGhostLists`), for the levels' lists and the records it was built with */
  let ghostLists: MultiDrawBaseData[] | undefined;
  let ghostListsLevels: readonly MultiDrawBaseData[] | undefined;
  let ghostListsArgs: StorageBuffer | undefined;
  /** `getSegmentData` of the layout */
  let segmentDataCopy: Float32Array | undefined;
  /** the largest scale of each segment's instances (`rasterized` scales the largest sphere by the instance's) */
  let segmentScales = new Float32Array(0);
  /**
   * per member its transforms' largest scale and the cells' versions it was taken at: a pass over the member's
   * instances, so again for the members that changed alone (a member added to thousands is one member's)
   */
  const memberScales = new WeakMap<object, { transform: number; poses: number; count: number; scale: number }>();
  let rasterDispatched = false;
  let secondPending = false;
  let secondDispatched = false;
  /** per list its second phase's (`getSecondLists`): the same object each frame */
  const secondListOf = new WeakMap<MultiDrawBaseData, MultiDrawBaseData>();
  /**
   * What the cells were split from (`syncLayout`), per member: its grid, the grid's layout and placement
   * (`moveInstanceGrid`), its transforms' and bounds' versions. A member's grid moved from the same layout builds the
   * cells again (`moveLayout`), not the rest of the layout
   */
  const splitGrids: (InstanceGrid | undefined)[] = [];
  const splitLayouts: (InstanceGrid | undefined)[] = [];
  const splitPlacements: Mat4[] = [];
  const splitTransforms: number[] = [];
  const splitBounds: number[] = [];
  /** the cells laid out and built on the GPU at the next dispatch (`placeCells`) */
  let cellsPending = false;
  /** `segmentScales` of the split's instances, what a move scales */
  let splitScales = new Float32Array(0);
  let scalesSplit = false;

  /**
   * Per segment what the layout reads of its member (`refreshSegments`): its segment data's row but the first slot
   * (`getSegmentData`), its draws and its levels' counts (`layoutRegions`), its bounds and invariant radius
   * (`layoutCells`)
   */
  let segmentRows = new Float32Array(0);
  let segmentDraws = new Uint32Array(0);
  /** per segment and level (`MaxCullLevels` a segment) its count, where `segmentLeveled` (else its draws at each) */
  let segmentLevelCounts = new Uint32Array(0);
  /** per segment and level its first index or vertex after the segment's (`LodLevelsValue`'s `first`: a mesh's levels) */
  let segmentLevelFirsts = new Uint32Array(0);
  let segmentLeveled = new Uint8Array(0);
  /** per segment the levels of its ghost's regions (`getGhostLevels`), where `segmentLeveled` */
  let segmentGhostLevels = new Uint8Array(0);
  /** per segment the largest class its surfaces are drawn by (`LodLevelsValue.classTriangles`) */
  let segmentClassTriangles = new Uint32Array(0);
  const segmentSpheres: Sphere3D[] = [];
  let segmentRadii = new Float32Array(0);

  function refreshSegment(s: number) {
    const member = layoutCellsOf[s];
    const o = s * CullSegmentFloats;
    const { center, radius } = member.invariantBoundingSphere.ref.value;
    segmentRows[o] = center[0];
    segmentRows[o + 1] = center[1];
    segmentRows[o + 2] = center[2];
    segmentRows[o + 3] = radius;
    segmentRows[o + 5] = member.padding?.ref.value ?? 0;
    // gridless members draw at full detail at each level they overlap, as the CPU culling (`cullSegment`)
    // (levels of ranges, a mesh's, by their ranges all the same: each its own indices)
    const levels = member.lodLevels?.ref.value;
    const gridless = !hasInstanceCells(member) && !levels?.ranges;
    const memberLevels = !gridless ? levels : undefined;
    for (let j = 0; j < MaxCullLevels; ++j) segmentRows[o + 8 + j] = memberLevels?.[j]?.[3] ?? 1;
    segmentDraws[s] = member.drawCount.ref.value;
    segmentClassTriangles[s] = getIsoClassTriangles(levels?.classTriangles, segmentCount);
    const leveled = levelCount > 0 && memberLevels !== undefined;
    segmentLeveled[s] = leveled ? 1 : 0;
    if (leveled) {
      const ghost = getGhostLevels(memberLevels);
      segmentGhostLevels[s * 2] = ghost.near;
      segmentGhostLevels[s * 2 + 1] = ghost.far;
      for (let j = 0; j < levelCount; ++j) {
        // a member of fewer levels than the object's (the first member's; its own changed, the members not grouped
        // again yet: a list's targets made over frames): all of its draw at the levels it lacks
        const level = memberLevels[j] as LodLevelsValue[0] | undefined;
        const first = level?.[5] ?? 0;
        // a level that is all of the member's draw (`LodWholeCount`): its count as it is now
        const count = level ? level[2] : LodWholeCount;
        segmentLevelCounts[s * MaxCullLevels + j] =
          count === LodWholeCount ? Math.max(0, segmentDraws[s] - first) : count;
        segmentLevelFirsts[s * MaxCullLevels + j] = first;
        // drawn nowhere at a level of no triangles: not listed there, nor at the coarsest for want of room there
        if (segmentLevelCounts[s * MaxCullLevels + j] === 0) segmentRows[o + 8 + j] = 0;
      }
    }
    segmentSpheres[s] = member.boundingSphere.ref.value;
    segmentRadii[s] = radius;
  }

  /** the segments' reads (`refreshSegment`) */
  function refreshSegments() {
    if (segmentDraws.length !== segmentCount) {
      segmentRows = new Float32Array(segmentCount * CullSegmentFloats);
      segmentDraws = new Uint32Array(segmentCount);
      segmentLevelCounts = new Uint32Array(segmentCount * MaxCullLevels);
      segmentLevelFirsts = new Uint32Array(segmentCount * MaxCullLevels);
      segmentLeveled = new Uint8Array(segmentCount);
      segmentGhostLevels = new Uint8Array(segmentCount * 2);
      segmentClassTriangles = new Uint32Array(segmentCount);
      segmentRadii = new Float32Array(segmentCount);
      segmentSpheres.length = segmentCount;
    }
    for (let s = 0; s < segmentCount; ++s) refreshSegment(s);
  }

  /**
   * the levels' kind for the cull (`uLevelRanges`: 0 not ranges, 1 ranges, 2 ranges whose band is by each part's
   * distance) and the programs' band by part (`dLevelBand`), as an object culled on the CPU (`MergedRenderable`)
   */
  function syncLevelRanges() {
    const levels = merged.cullLevels()?.ref.value as LodLevelsValue | undefined;
    const byPart = hasLevelBandByPart(levels);
    ValueCell.updateIfChanged(levelRangesCell, levels?.ranges ? (byPart ? 2 : 1) : 0);
    ValueCell.updateIfChanged(culledValues.dLevelBand, byPart);
  }

  function syncLayout() {
    MergedCullerCounts.layouts += 1;
    scalesSplit = true;
    const lodLevels = merged.cullLevels()?.ref.value;
    levelCount = lodLevels ? Math.min(lodLevels.length, MaxCullLevels) : 0;
    instanceCount = values.instanceCount.ref.value;
    segmentCount = segments.count;
    cutRegions = wantsCut();
    refreshSegments();

    setSegmentScales();
    // what a move or poses alone are told from (`isLayoutMoved`, `isPosesChange`)
    for (let s = 0; s < segmentCount; ++s) {
      const member = members[s];
      const grid = member.instanceGrid.ref.value;
      splitGrids[s] = grid;
      splitLayouts[s] = grid.layout ?? grid;
      splitPlacements[s] = Mat4.copy(splitPlacements[s] ?? Mat4(), grid.placement ?? IdentityPlacement);
      splitTransforms[s] = member.aTransform.ref.version;
      splitBounds[s] = member.boundingSphere.ref.version;
    }
    splitGrids.length = splitLayouts.length = splitPlacements.length = segmentCount;
    splitTransforms.length = splitBounds.length = segmentCount;

    // the clip objects after the segments (`syncClip`)
    // then the levels' targets and the regions' rooms (`layoutClasses`, `layoutRegions`)
    // and the cut regions (`layoutCutLevel`), of the levels, the ghost's two (none) and the classes
    const levels = Math.max(1, levelCount);
    const cutVec4s = Math.ceil(((levels + 2) * segmentCount + levels * levelClasses) / 2);
    // last the segments the kernels' workgroups start in
    workgroupBase = getCutBase() + (cutRegions ? cutVec4s : 0);
    const workgroups = Math.ceil(instanceCount / InstanceCopyKernel.workgroupSize[0]);
    ensure(segmentData, (workgroupBase + Math.ceil((workgroups + 1) / 2)) * 16);
    segmentDataCopy = getSegmentData();
    segmentData.ref.value.write(segmentDataCopy);
    writeWorkgroups();
    syncClip(true);
    layoutCells();

    ValueCell.updateIfChanged(levelCountCell, levelCount);
    syncLevelRanges();
    ValueCell.updateIfChanged(copyValues.uInstanceCount, instanceCount);
    ValueCell.updateIfChanged(copyValues.uSegmentCount, segmentCount);
    ValueCell.updateIfChanged(copyValues.uWorkgroupBase, workgroupBase);
    layoutRegions();
  }
  /** the first vec4 in `segmentData` of the segments the kernels' workgroups start in (`getWorkgroupSegments`) */
  let workgroupBase = 0;
  function writeWorkgroups() {
    const size = InstanceCopyKernel.workgroupSize[0];
    segmentData.ref.value.write(getWorkgroupSegments(segments, instanceCount, size, slotDeltas), workgroupBase * 16);
  }

  /** The cells built again at the next dispatch: the data written by then (`syncInstances`) */
  function layoutCells() {
    cellsPending = true;
  }
  /** cells held with the poses let go, as those move or with them */
  function dropSharedCells() {
    if (!hasSharedCells) return;
    hasSharedCells = false;
    ValueCell.update(instanceCells, createBuffer(16, 'culled instance cells'));
    cellsPending = true;
  }
  /**
   * The cells: one grid over all instances, by position (`getSceneGrid`, from the members' bounds and spheres by their
   * segments' largest scales). Of an object with a good part of its list's copies those held once with the poses
   * (`PoseHolder.holdCells`), a cell as many of the list's as else of its own; of fewer its own, as it would test
   * thousands of cells for few copies
   */
  function placeCells(): SceneGrid {
    const radii = new Float32Array(segmentCount);
    for (let s = 0; s < segmentCount; ++s) {
      // read again: a move changes their bounds alone
      const member = layoutCellsOf[s];
      segmentSpheres[s] = member.boundingSphere.ref.value;
      segmentRadii[s] = member.invariantBoundingSphere.ref.value.radius;
      radii[s] = segmentRadii[s] * segmentScales[s];
    }
    const { sceneCellInstances, sharedCellsShare } = MergedCullerLimits;
    const createGrid = (count: number) =>
      getSceneGrid(segmentSpheres, radii, segments.instanceCounts, count, sceneCellInstances);
    let grid: SceneGrid;
    const isLarge = !!held && instanceCount * sharedCellsShare >= holder!.particles;
    const of = isLarge ? holder!.holdCells(createGrid(Math.max(instanceCount, holder!.particles))) : undefined;
    if (of) {
      const classes = getCellClasses(of.grid, radii);
      held!.parts.forEach((p, s) => {
        if (p >= 0 && of.placed[p]) classes[s] = PlacedCells;
      });
      grid = { ...of.grid, classes };
      if (!hasSharedCells) instanceCells.ref.value.destroy();
      hasSharedCells = true;
      ValueCell.updateIfChanged(instanceCells, holder!.cells!);
    } else {
      dropSharedCells();
      holder?.releaseCells();
      ensure(instanceCells, instanceCount * 4);
      grid = createGrid(instanceCount);
    }
    ValueCell.updateIfChanged(copyValues.uSharedCells, of ? 1 : 0);
    ValueCell.updateIfChanged(copyValues.uDrawnBit, of ? of.bit : 31);
    cellCount = grid.cellCount;
    ensure(cellSpheres, cellCount * 16);
    ensure(cellLevels, cellCount * 4);
    ValueCell.updateIfChanged(cellValues.uCellCount, cellCount);
    groups.layout(instanceCount >= MergedCullerLimits.groupedInstances ? instanceCount : 0);
    cellsPending = false;
    return grid;
  }

  /** the first vec4 in `segmentData` after the segments and the clip objects (`layoutClasses`) */
  const getTargetBase = () => (segmentCount * CullSegmentFloats) / 4 + Clip.MaxObjectCount * ClipStorageVec4s;
  /** whether `segmentData` has space for targets and rooms, the raster's too (turned on without it made again) */
  const hasRooms = () => tellsNearest || hasItemClasses || levelCount > 1;
  /** the first vec4 in `segmentData` after the targets */
  const getCapacityBase = () =>
    getTargetBase() + (hasRooms() ? Math.ceil((2 * Math.max(1, levelCount) * segmentCount) / 2) : 0);
  /** the first vec4 in `segmentData` after the rooms */
  const getCutBase = () => {
    const levels = Math.max(1, levelCount);
    const rooms = (2 * levels + 1) * segmentCount + levels * levelClasses;
    return getCapacityBase() + (hasRooms() ? Math.ceil(rooms / 4) : 0);
  };
  /**
   * Whether the copies cut have regions of their own: an object that draws a solid interior's caps, a surface or tubes
   * (never the sphere raster's)
   */
  const wantsCut = () => MergedCullerLimits.cutRegions && hasSolidInteriorCaps(values);
  /**
   * Whether the levels' regions but the coarsest are smaller than their instances, in an object of many: an instance is
   * drawn at one or two of its levels (a mesh's ranges, spheres), at each its extent reaches with a band by part; the
   * raster's regions as the levels' (`offerCounts` grows them)
   */
  const isPacked = () =>
    levelCount > 1 &&
    (levelRangesCell.ref.value === 0 || !rasterRegions) &&
    levelCount * instanceCount > MergedCullerLimits.regionSlots &&
    drawsCoarsest();
  /**
   * Whether every segment drawn at some level draws at the coarsest, where its copies without room go: not a finer
   * level's surfaces, whose coarser ones are another object's
   */
  function drawsCoarsest() {
    for (let s = 0; s < segmentCount; ++s) {
      if (!segmentLeveled[s]) continue;
      const o = s * MaxCullLevels;
      if (segmentLevelCounts[o + levelCount - 1] > 0) continue;
      for (let j = 0; j < levelCount - 1; ++j) if (segmentLevelCounts[o + j] > 0) return false;
    }
    return true;
  }
  /** the regions with targets: the levels', then the raster's */
  const getTargetRegions = () => (rasterRegions ? 2 : 1) * Math.max(1, levelCount);
  /** the slots of a region of `count` instances, `k` its place in `needed` */
  const getRoom = (count: number, k: number) =>
    Math.min(
      count,
      Math.max(
        MergedCullerLimits.regionLeast,
        Math.ceil(count / RegionRoom.share),
        Math.ceil(needed[k] * RegionRoom.grow),
      ),
    );
  /**
   * Which class draws a segment at a level (`IsoClasses`, by its count: a count not read back yet is above them all),
   * and where its instances go (`uTargetBase`): a level's region the classes' first, each as many slots as its segments
   * have instances, then the other segments' as before, so no more slots than without; the raster's regions after the
   * levels', of no classes. Returns per region and segment its counter and the first slot of its region
   */
  function layoutClasses(levels: number, classBase: number, records: Uint32Array, classWords: number) {
    segmentClasses = new Int8Array(levels * segmentCount);
    usedClasses = new Uint8Array(levels * levelClasses);
    const regions = getTargetRegions();
    const targets = new Uint32Array(regions * segmentCount * 2);
    // smaller regions one after another, each level's by what it takes up, after the coarsest's and the ghost's
    let next = regionSlots;
    for (let j = 0; j < regions; ++j) {
      for (let s = 0; s < segmentCount && j < levels; ++s) segmentClasses[j * segmentCount + s] = getSegmentClass(j, s);
      const isRoomy = !packed || j % levels === levels - 1;
      if (!isRoomy) regionStarts[j] = next;
      const slots = layoutClassLevel(j, classBase, records, classWords, targets);
      levelRooms[j] = isRoomy ? slots : Math.min(Math.ceil(slots * RegionRoom.spare), instanceCount);
      if (!isRoomy) next += levelRooms[j];
    }
    regionSlots = next;
    MergedCullerCounts.classes = usedClasses.reduce((n, used) => n + used, 0);
    segmentData.ref.value.write(targets, getTargetBase() * 16);
    classesChanged = true;
    return targets;
  }
  const getSegmentClass = (j: number, s: number) => {
    if (!hasClasses) return -1;
    const count = segmentLeveled[s] ? segmentLevelCounts[s * MaxCullLevels + j] : segmentDraws[s];
    return hasItemClasses
      ? getStageClassOf(getLevelItems(j, s, count), itemClassSizes)
      : getIsoClass(count, segmentClassTriangles[s]);
  };
  /**
   * the items segment `s` draws at level `j` (of `count` indices): a sphere level's its strided count's, a tube's its
   * points (one where its level's pattern is of its first alone, the octahedron)
   */
  const getLevelItems = (j: number, s: number, count: number) =>
    isTubes
      ? Math.min(segmentDraws[s] / items!.pattern.length, getLevelPattern(j).geometryItems ?? Infinity)
      : count / items!.pattern.length;
  /** the pattern of level `j`'s draws of items: a tube's level's, else the items' own */
  const getLevelPattern = (j: number) =>
    itemLevels
      ? itemLevels.patterns[
          getItemListPattern(resources.limits, itemLevels.patterns, getItemLevel(), levelCount > 0, j, getMemberItems())
        ]
      : items!;
  /** the draw count of class `c` at level `j`: its triangles' vertices, or its items' indices */
  const getClassDrawCount = (j: number, c: number) =>
    hasItemClasses ? getPatternDrawCount(getLevelPattern(j), itemClassSizes[c] ?? 0) : IsoClasses[c] * 3;
  /**
   * `layoutClasses` of level `j` (past them a raster region), by its segments' classes (`segmentClasses`): its region, its classes' records and its
   * segments' targets, their rooms where `packed`; returns the slots it takes up
   */
  function layoutClassLevel(
    j: number,
    classBase: number,
    records: Uint32Array,
    classWords: number,
    targets: Uint32Array,
  ) {
    const count = levelClasses;
    const { instanceCounts } = segments;
    const next = new Uint32Array(count + 1);
    const levels = Math.max(1, levelCount);
    const isRaster = j >= levels;
    const ofClasses = hasClasses && !isRaster;
    const isSmall = packed && j % levels < levels - 1;
    const neededFirst = isRaster ? levels * levelClasses : 0;
    if (ofClasses) usedClasses.fill(0, j * count, (j + 1) * count);
    for (let s = 0; s < segmentCount && ofClasses; ++s) {
      const c = segmentClasses[j * segmentCount + s];
      if (c < 0) continue;
      usedClasses[j * count + c] = 1;
      next[c + 1] += instanceCounts[s];
    }
    next[0] = regionStarts[j];
    for (let c = 0; c < count && ofClasses; ++c) {
      const k = j * count + c;
      if (isSmall) next[c + 1] = getRoom(next[c + 1], levels * segmentCount + k);
      if (packed) capacities[classBase + k] = next[c + 1];
      next[c + 1] += next[c];
      const o = classWords + k * wordsOfClass;
      records[o] = getClassDrawCount(j, c);
      records[o + wordsOfClass - 1] = next[c];
    }
    // the other segments' after the classes'
    let first = ofClasses ? next[count] : next[0];
    for (let s = 0; s < segmentCount; ++s) {
      const k = j * segmentCount + s;
      const c = isRaster ? -1 : segmentClasses[k];
      targets[k * 2] = c < 0 ? k : classBase + j * count + c;
      targets[k * 2 + 1] = c < 0 ? first : next[c];
      if (c >= 0) continue;
      const room = isSmall ? getRoom(instanceCounts[s], neededFirst + k) : instanceCounts[s];
      if (packed) capacities[k] = room;
      first += room;
    }
    return first - regionStarts[j];
  }

  /**
   * The cut regions of level `j` by its regions as laid out (`cutTable`), from `cutStarts[j]` on; returns the slots they
   * take up
   */
  function layoutCutLevel(j: number, classBase: number) {
    const { instanceCounts } = segments;
    const ofClasses = new Float64Array(levelClasses);
    let next = cutStarts[j];
    const put = (k: number, count: number) => {
      const room = getCutRoom(packed ? Math.min(count, capacities[k]) : count);
      cutTable[k * 2] = next;
      cutTable[k * 2 + 1] = room;
      next += room;
    };
    for (let s = 0; s < segmentCount; ++s) {
      const k = j * segmentCount + s;
      const c = hasClasses ? segmentClasses[k] : -1;
      if (c >= 0) ofClasses[c] += instanceCounts[s];
      put(k, c >= 0 ? 0 : instanceCounts[s]);
    }
    for (let c = 0; c < levelClasses && hasClasses; ++c) put(classBase + j * levelClasses + c, ofClasses[c]);
    return next - cutStarts[j];
  }
  /** all levels' cut regions, after the slots of the others (`regionSlots`) */
  function layoutCuts(levels: number, classBase: number) {
    cutTable = new Uint32Array(recordCount * 2);
    cutStarts = new Uint32Array(levels);
    cutRooms = new Uint32Array(levels);
    for (let j = 0; j < levels; ++j) {
      cutStarts[j] = regionSlots;
      // (a segment of another class moves the slots of its level's alone, `levelsRegions`)
      cutRooms[j] = Math.ceil(layoutCutLevel(j, classBase) * RegionRoom.spare);
      regionSlots += cutRooms[j];
    }
    segmentData.ref.value.write(cutTable, getCutBase() * 16);
  }

  /** `data` into the records of both phases at `byteOffset`, and into the cut copies' of the same draws */
  function writeArgs(data: Uint32Array, byteOffset: number) {
    for (const buffer of [args.ref.value, secondArgs.ref.value]) {
      buffer.write(data, byteOffset);
      if (cutRegions) buffer.write(data, argsBytes + byteOffset);
    }
  }

  /**
   * The regions of the layout and their records, apart from the cells (`syncLayout`): the raster's and the ghost's
   * turned on at a dispatch lay these out again, not the cells nor the instances' data
   */
  function layoutRegions() {
    const levels = Math.max(1, levelCount);
    // the levels' regions, with raster regions those again, then the ghost's one or two
    ghostFar = isGhostFar();
    const ghostRegions = ghostRegion ? (ghostFar ? 2 : 1) : 0;
    const regions = (rasterRegions ? 2 : 1) * levels + ghostRegions;
    regionCount = regions;
    ghostIndex = ghostRegion ? regions - ghostRegions : 0;
    packed = isPacked();
    growPending = false;
    if (hasItemClasses) itemClassSizes = getItemClassSizes(getMemberItems(), 1);
    const neededCount = levels * (2 * segmentCount + levelClasses);
    if (needed.length !== neededCount) needed = new Uint32Array(neededCount);
    if (regionStarts.length !== regions) regionStarts = new Uint32Array(regions);
    if (levelRooms.length !== getTargetRegions()) levelRooms = new Uint32Array(getTargetRegions());
    if (packed) {
      // the coarsest level's, its raster's and the ghost's, then the smaller ones (`layoutClasses`)
      regionStarts[levels - 1] = 0;
      regionSlots = instanceCount;
      if (rasterRegions) {
        regionStarts[2 * levels - 1] = regionSlots;
        regionSlots += instanceCount;
      }
      for (let g = 0; g < ghostRegions; ++g) {
        regionStarts[ghostIndex + g] = regionSlots;
        regionSlots += instanceCount;
      }
    } else {
      for (let k = 0; k < regions; ++k) regionStarts[k] = k * instanceCount;
      regionSlots = regions * instanceCount;
    }

    const classBase = regions * segmentCount;
    const classCount = hasClasses ? levels * levelClasses : 0;
    argsBytes = classBase * stride + classCount * classStride;
    recordCount = classBase + classCount;

    // the cut copies' after all others, as many
    const parts = cutRegions ? 2 : 1;
    ensure(counters, recordCount * 4 * parts);
    if (tellsNearest) ensure(nearest, segmentCount * 4);
    ensure(args, argsBytes * parts);
    ensure(secondArgs, argsBytes * parts);

    // the records' words but the instance count: the level's count, first vertex or index, the region's first instance
    const records = new Uint32Array(argsBytes / 4);
    const hasTargets = hasClasses || packed;
    roomsVersion += 1;
    if (packed) capacities = new Uint32Array(recordCount).fill(0xffffffff);
    const targets = hasTargets ? layoutClasses(levels, classBase, records, classBase * words) : undefined;
    if (packed) segmentData.ref.value.write(capacities, getCapacityBase() * 16);
    if (cutRegions) layoutCuts(levels, classBase);
    sizeIndices();
    layoutRecords = records;
    layoutTargets = targets;
    chunkCapacity = 0;
    const memberItems = getMemberItems();
    for (let k = 0; k < regions; ++k) {
      for (let s = 0; s < segmentCount; ++s) {
        chunkCapacity += writeRecord(records, targets, k, s, levels, memberItems);
      }
    }
    writeArgs(records, 0);

    ValueCell.updateIfChanged(argsValues.uRecordCount, recordCount);
    ValueCell.updateIfChanged(argsValues.uClassBase, classBase);
    ValueCell.updateIfChanged(copyValues.uTargetBase, hasTargets ? getTargetBase() : 0);
    ValueCell.updateIfChanged(copyValues.uCapacityBase, packed ? getCapacityBase() : 0);
    ValueCell.updateIfChanged(copyValues.uCutBase, cutRegions ? getCutBase() : 0);
    ValueCell.updateIfChanged(copyValues.uCutCounters, recordCount);
    ValueCell.updateIfChanged(argsValues.uCutWords, argsBytes / 4);
    ValueCell.updateIfChanged(copyValues.uGhostStart, regionStarts[ghostIndex]);
    ValueCell.updateIfChanged(copyValues.uGhostFar, ghostFar ? 1 : 0);
    ghostLists = undefined;
    ValueCell.updateIfChanged(copyValues.uRasterLevels, rasterRegions ? levels : 0);
  }

  /** the records and the classes' targets as laid out: what a level written alone writes into (`levelsRegions`) */
  let layoutRecords = new Uint32Array(0);
  let layoutTargets: Uint32Array | undefined;
  /** the largest member's items: a record one draw of a list's pattern (`getItemListPattern`) */
  const getMemberItems = () => (items ? merged.values.drawCountMax.ref.value / items.pattern.length : 0);

  /**
   * Segment `s`'s record of region `k`, from its draws and levels as read (`refreshSegments`): the raster's chunks it
   * takes (`chunkCapacity`)
   */
  function writeRecord(
    records: Uint32Array,
    targets: Uint32Array | undefined,
    k: number,
    s: number,
    levels: number,
    memberItems: number,
  ) {
    // a raster region as its level's, the ghost's as their lists' (`getGhostList`)
    const isGhost = ghostRegion && k >= ghostIndex;
    const j = !isGhost
      ? k % levels
      : segmentLeveled[s] && !itemLevels
        ? Math.min(segmentGhostLevels[s * 2 + k - ghostIndex], levels - 1)
        : getGhostItemLevel(k > ghostIndex);
    const o = (k * segmentCount + s) * words;
    records[o] = segmentLeveled[s] ? segmentLevelCounts[s * MaxCullLevels + j] : segmentDraws[s];
    // quads of 6 vertices (or indices) a sphere
    const chunks = k === j && !isGhost ? Math.ceil(records[o] / 6 / 64) * segments.instanceCounts[s] : 0;
    const first = targets && !isGhost ? targets[(k * segmentCount + s) * 2 + 1] : regionStarts[k] + regionBaseOf(s);
    // the level's range of the segment's indices or vertices (a mesh's levels), from its first
    const levelFirst = segmentLeveled[s] ? segmentLevelFirsts[s * MaxCullLevels + j] : 0;
    if (indexed && items && itemLevels) {
      // the pattern of the level's list, or the one drawn; the items the segment's, from its first vertex
      const drawn = getItemListPattern(
        resources.limits,
        itemLevels.patterns,
        getItemLevel(),
        levelCount > 0,
        j,
        memberItems,
      );
      records[o] = getPatternDrawCount(itemLevels.patterns[drawn], segmentDraws[s] / items.pattern.length);
      records[o + 3] = (segments.elementOffsets[s] / 4 / items.pattern.length) * items.verticesPerItem;
      records[o + 4] = first;
    } else if (indexed && items) {
      // the first index (`elementOffsets` in bytes) as the segment's first item, by its first vertex
      records[o + 3] = ((segments.elementOffsets[s] / 4 + levelFirst) / items.pattern.length) * items.verticesPerItem;
      records[o + 4] = first;
    } else if (indexed) {
      records[o + 2] = segments.elementOffsets[s] / 4 + levelFirst;
      records[o + 4] = first;
    } else {
      records[o + 2] = segments.drawBases[s] + levelFirst;
      records[o + 3] = first;
    }
    return chunks;
  }

  /**
   * The records of the segments of `changed` written again, their levels' counts and firsts others (`levelsLayout`): as
   * `layoutRegions`, the rest as it is. A segment of another class at a level moves the slots of the level's region:
   * all of that level's again, the other levels' not
   */
  function levelsRegions(changed: readonly number[]) {
    // a record's count its level's pattern's (`writeRecord`), not the one the chunks are by
    if (itemLevels || packed !== isPacked() || ghostFar !== isGhostFar()) return layoutRegions();
    const levels = Math.max(1, levelCount);
    const classBase = regionCount * segmentCount;
    const records = layoutRecords;
    const targets = layoutTargets;
    const memberItems = getMemberItems();
    for (let k = 0; k < regionCount; ++k) {
      let whole = false;
      if (targets && k < levels) {
        for (const s of changed) {
          const c = getSegmentClass(k, s);
          whole ||= c !== segmentClasses[k * segmentCount + s];
          segmentClasses[k * segmentCount + s] = c;
        }
      }
      if (whole) {
        const slots = layoutClassLevel(k, classBase, records, classBase * words, targets!);
        // past the slots the level was given: all regions again
        if (packed && slots > levelRooms[k]) return layoutRegions();
        if (packed) writeRooms(k, classBase);
        if (cutRegions) {
          if (layoutCutLevel(k, classBase) > cutRooms[k]) return layoutRegions();
          writeCutLevel(k, classBase);
        }
        classesChanged = true;
        const t = k * segmentCount * 2;
        segmentData.ref.value.write(targets!.subarray(t, t + segmentCount * 2), getTargetBase() * 16 + t * 4);
        const o = classBase * words + k * levelClasses * wordsOfClass;
        writeArgs(records.subarray(o, o + levelClasses * wordsOfClass), o * 4);
      }
      // the others of a level laid out whole: their first slot alone
      if (whole) {
        const t = k * segmentCount * 2 + 1;
        const f = k * segmentCount * words + words - 1;
        for (let s = 0; s < segmentCount; ++s) records[f + s * words] = targets![t + s * 2];
      }
      // the chunks of the records as they were, by their counts
      const j = k < levels ? k : -1;
      for (const s of changed) {
        if (j >= 0) {
          const before = records[(k * segmentCount + s) * words];
          chunkCapacity -= Math.ceil(before / 6 / 64) * segments.instanceCounts[s];
        }
        chunkCapacity += writeRecord(records, targets, k, s, levels, memberItems);
      }
      const base = k * segmentCount;
      if (whole) {
        writeArgs(records.subarray(base * words, (base + segmentCount) * words), base * stride);
      } else {
        for (const buffer of [args.ref.value, secondArgs.ref.value]) {
          writeRows(buffer, records, changed, words, base * words, 0);
          if (cutRegions) writeRows(buffer, records, changed, words, base * words, argsBytes);
        }
      }
    }
    ghostLists = undefined;
  }

  /**
   * The rows of `changed` (ascending) of `array`, `size` words a row from word `first` on, written into `target` at
   * `byteOffset` on: those near each other by one write with the rows between (as they are)
   */
  function writeRows(
    target: StorageBuffer,
    array: Float32Array | Uint32Array,
    changed: readonly number[],
    size: number,
    first: number,
    byteOffset: number,
  ) {
    for (let i = 0, il = changed.length; i < il; ) {
      const begin = changed[i];
      let end = begin + 1;
      for (++i; i < il && changed[i] - end <= NearRows; ++i) end = changed[i] + 1;
      target.write(array.subarray(first + begin * size, first + end * size), byteOffset + (first + begin * size) * 4);
    }
  }

  /** level `k`'s rooms (`capacities`) written */
  function writeRooms(k: number, classBase: number) {
    roomsVersion += 1;
    const base = getCapacityBase() * 16;
    const ofSegments = k * segmentCount;
    segmentData.ref.value.write(capacities.subarray(ofSegments, ofSegments + segmentCount), base + ofSegments * 4);
    if (!hasClasses) return;
    const ofClasses = classBase + k * levelClasses;
    segmentData.ref.value.write(capacities.subarray(ofClasses, ofClasses + levelClasses), base + ofClasses * 4);
  }

  /** level `k`'s cut regions (`cutTable`) written */
  function writeCutLevel(k: number, classBase: number) {
    const base = getCutBase() * 16;
    const ofSegments = k * segmentCount * 2;
    segmentData.ref.value.write(cutTable.subarray(ofSegments, ofSegments + segmentCount * 2), base + ofSegments * 4);
    if (!hasClasses) return;
    const ofClasses = (classBase + k * levelClasses) * 2;
    segmentData.ref.value.write(cutTable.subarray(ofClasses, ofClasses + levelClasses * 2), base + ofClasses * 4);
  }

  /** what the culls counted, read back (`offerCounts`) */
  const countReads = createCullReads(compute, resources.pending, { label: 'culled counts' });
  /**
   * The counters of the cull just recorded, or to be with its batch, to be read back where the regions are smaller than
   * their instances: those past a region's room (drawn coarser) have it laid out larger at the next dispatch, a frame
   * asked for (a settled promise tracked as pending work). Not with the wants (`MergedCuller.nearest`): an image's culls
   * tell none, nor any's once all wanted is made
   */
  function offerCounts(kind: CullKind) {
    if (!packed) return;
    const layout = roomsVersion;
    const classBase = regionCount * segmentCount;
    countReads.offer(kind, [{ buffer: counters.ref.value, byteOffset: 0, byteLength: recordCount * 4 }], ([data]) => {
      // laid out again since: by other counters
      if (layout !== roomsVersion) return;
      const counts = new Uint32Array(data);
      // by the counts of another cull read meanwhile
      const isGrowing = growPending;
      const take = (counter: number, k: number) => {
        if (counts[counter] <= needed[k]) return;
        needed[k] = counts[counter];
        if (counts[counter] > capacities[counter]) growPending = true;
      };
      // the coarsest level's not: room for all
      for (let k = 0, kl = (levelCount - 1) * segmentCount; k < kl; ++k) take(k, k);
      const classes = hasClasses ? (levelCount - 1) * levelClasses : 0;
      for (let c = 0; c < classes; ++c) take(classBase + c, levelCount * segmentCount + c);
      if (rasterRegions) {
        const first = levelCount * segmentCount;
        const place = first + levelCount * levelClasses;
        for (let k = 0, kl = (levelCount - 1) * segmentCount; k < kl; ++k) take(first + k, place + k);
      }
      if (!growPending || isGrowing) return;
      MergedCullerCounts.grown += 1;
      dataVersion += 1;
      void resources.pending.track(Promise.resolve(), 'culled regions grown');
    });
  }

  /** `setIdentityOrder`'s order, for as many instances as the layout's */
  let identityOrder: Uint32Array | undefined;
  /** `identityOrder`'s buffer, held while it is set */
  let orderBuffer: StorageBuffer | undefined;
  /** the draws' indices the order, not the regions (`MergedCuller.bindRegions`) */
  let isOrderBound = false;
  /** the indices' buffer for the regions laid out, a far larger one replaced */
  function sizeIndices() {
    const bytes = regionSlots * 4;
    const { byteLength } = indices.ref.value;
    if (byteLength < bytes || (byteLength > 2 * bytes && byteLength > MergedCullerLimits.regionSlots * 4)) {
      indices.ref.value.destroy();
      ValueCell.update(indices, createBuffer(bytes, 'culled instance indices'));
    }
    if (identityOrder && identityOrder.length !== instanceCount) setIdentityOrder(undefined);
    bindIndices();
  }
  function bindIndices() {
    ValueCell.updateIfChanged(drawnIndices, isOrderBound && orderBuffer ? orderBuffer : indices.ref.value);
  }
  function setIdentityOrder(order: Uint32Array | undefined) {
    identityOrder = order && order.length === instanceCount ? order : undefined;
    if (!identityOrder || instanceCount === 0) {
      orderBuffer?.destroy();
      orderBuffer = undefined;
    } else {
      if (!orderBuffer || orderBuffer.byteLength !== identityOrder.byteLength) {
        orderBuffer?.destroy();
        orderBuffer = createBuffer(identityOrder.byteLength, 'culled instance order');
      }
      writeOrder(orderBuffer, identityOrder);
    }
    bindIndices();
  }
  /** the slots of the instances of `order` (each segment's own among its instances) */
  function writeOrder(buffer: StorageBuffer, order: Uint32Array) {
    if (!slotDeltas) return buffer.write(order);
    const { instanceBases } = segments;
    const n = order.length;
    const block = new Uint32Array(Math.min(n, MergedCullerLimits.dataBlockInstances));
    for (let b = 0, s = 0; b < n; b += block.length) {
      const m = Math.min(block.length, n - b);
      for (let i = 0; i < m; ++i) {
        while (s + 1 < segmentCount && b + i >= instanceBases[s + 1]) ++s;
        block[i] = order[b + i] + slotDeltas[s];
      }
      buffer.write(block.subarray(0, m), b * 4);
    }
  }

  /**
   * Whether the layout's split holds for the members as they are: each grid of the layout it was split from (the same
   * grid with the same transforms, or one moved from it, `moveInstanceGrid`), all else of the layout key the same; the
   * members moved alike or not (the cells built again)
   */
  function isLayoutMoved() {
    if (!isSameKey(getFixedKey(), fixedKey) || segments.count !== splitGrids.length) return false;
    for (let s = 0; s < segmentCount; ++s) {
      const member = members[s];
      const grid = member.instanceGrid.ref.value;
      if ((grid.layout ?? grid) !== splitLayouts[s]) return false;
      // the grid as split, its transforms or bounds (a gridless member's cell) changed: not a move
      if (
        grid === splitGrids[s] &&
        (member.aTransform.ref.version !== splitTransforms[s] || member.boundingSphere.ref.version !== splitBounds[s])
      ) {
        return false;
      }
    }
    return true;
  }
  const moveSegment = Mat4();

  /**
   * Whether the members' poses changed alone since the layout (`Particle.withPoses`'s
   * frames): each grid the one split and pending (its instances in their own order, the slots' words theirs), all
   * else of the layout key the same; a member with a built grid changed is laid out again
   */
  function isPosesChange() {
    if (!isSameKey(getFixedKey(), fixedKey) || segments.count !== splitGrids.length) return false;
    for (let s = 0; s < segmentCount; ++s) {
      const member = members[s];
      const grid = member.instanceGrid.ref.value;
      if (grid !== splitGrids[s]) return false;
      if (!grid.pending && member.aTransform.ref.version !== splitTransforms[s]) return false;
    }
    return true;
  }

  /**
   * Whether `key` differs from the layout's by members' levels alone (their cells' versions: `writeFixedKey`), as many
   * levels as laid out; which members' into `leveledSegments`
   */
  function isLevelsChange(key: Float64Array) {
    leveledSegments.length = 0;
    if (key.length !== layoutKey.length) return false;
    const fixed = 4 + members.length * 4;
    for (let i = 0, il = key.length; i < il; ++i) {
      if (key[i] === layoutKey[i]) continue;
      if (i < 4 || i >= fixed || (i - 4) % 4 !== 2) return false;
      leveledSegments.push((i - 4) >> 2);
    }
    const lodLevels = merged.cullLevels()?.ref.value;
    return (lodLevels ? Math.min(lodLevels.length, MaxCullLevels) : 0) === levelCount;
  }

  /** the members' changes (`Merged.memberChanges`) the layout's key was last compared with */
  const seenChanges = new Uint32Array(members.length);
  /**
   * Whether the members changed since the last sync (`Merged.memberChanges`) did so by their levels alone, as many
   * levels as laid out: those into `leveledSegments`, their versions into the layout's key. Where only observed cells
   * changed: of thousands of members, the few written compared, not a key of them all made
   */
  function takeLevelsChange() {
    leveledSegments.length = 0;
    const changes = merged.memberChanges;
    for (let s = 0, sl = members.length; s < sl; ++s) {
      if (changes[s] === seenChanges[s]) continue;
      const m = members[s];
      const o = 4 + s * 4;
      const p = 4 + members.length * 4 + s * 3;
      if (
        layoutKey[o] !== m.invariantBoundingSphere.ref.version ||
        layoutKey[o + 1] !== layoutCellsOf[s].drawCount.ref.value ||
        layoutKey[o + 3] !== (indexed ? segments.elementOffsets[s] : segments.drawBases[s]) ||
        layoutKey[p] !== m.instanceGrid.ref.version ||
        layoutKey[p + 1] !== m.aTransform.ref.version ||
        layoutKey[p + 2] !== m.boundingSphere.ref.version
      ) {
        return false;
      }
      if (layoutKey[o + 2] !== (layoutCellsOf[s].lodLevels?.ref.version ?? -1)) leveledSegments.push(s);
    }
    const lodLevels = merged.cullLevels()?.ref.value;
    if ((lodLevels ? Math.min(lodLevels.length, MaxCullLevels) : 0) !== levelCount) return false;
    for (const s of leveledSegments) {
      const version = layoutCellsOf[s].lodLevels?.ref.version ?? -1;
      layoutKey[4 + s * 4 + 2] = version;
      fixedKey[4 + s * 4 + 2] = version;
    }
    seenChanges.set(changes);
    return leveledSegments.length > 0;
  }

  /** the segments whose levels changed alone, ascending (`isLevelsChange`, `takeLevelsChange`) */
  const leveledSegments: number[] = [];
  /**
   * The levels changed alone (`isLevelsChange`): those segments' rows and records written again, not the others' (a
   * level made or let go is one of thousands of members', several a frame while a view moves)
   */
  function levelsLayout() {
    MergedCullerCounts.levels += 1;
    const changed = leveledSegments;
    const rows = segmentDataCopy!;
    const rowBases = new Uint32Array(rows.buffer, rows.byteOffset, rows.length);
    for (const s of changed) {
      refreshSegment(s);
      const o = s * CullSegmentFloats;
      rows.set(segmentRows.subarray(o, o + CullSegmentFloats), o);
      writeSegmentBases(rowBases, s);
    }
    writeRows(segmentData.ref.value, rows, changed, CullSegmentFloats, 0, 0);
    // the members' own level starts the raster reads in the culled data (`getCulledSegmentData`), as the vertex stage
    // reads them in `tSegment`: written again, the instances not
    if (instanceVersions !== '') {
      const tSegment = getSegmentTable();
      const size = CulledSegmentVec4s * 4;
      const row = new Float32Array(size);
      const views = getCulledSegmentViews(row);
      const base = CulledData.segmentByteOffset(instanceCount, dataSerial);
      for (const s of changed) {
        if (held) {
          const o = held.numbers[s] * size;
          if (o < 0 || !writeCulledSegmentRow(held.views, o, segments, s, tSegment)) continue;
          data.ref.value.write(held.rows.subarray(o, o + size), HeldRowsOffset + o * 4);
        } else {
          writeCulledSegmentRow(views, 0, segments, s, tSegment);
          data.ref.value.write(row, base + s * size * 4);
        }
      }
    }
    syncLevelRanges();
    levelsRegions(changed);
  }

  /** The poses changed alone (`isPosesChange`): the cells built again from the instances as they are now */
  function posesLayout() {
    MergedCullerCounts.poses += 1;
    for (let s = 0; s < segmentCount; ++s) {
      splitTransforms[s] = members[s].aTransform.ref.version;
      splitBounds[s] = members[s].boundingSphere.ref.version;
    }
    layoutCells();
  }
  /** segment `s`'s move since the cells were laid out (`placement · placement_split⁻¹`) into `out` */
  function getSegmentMove(s: number, out: Mat4) {
    const placement = members[s].instanceGrid.ref.value.placement ?? IdentityPlacement;
    return Mat4.mul(out, placement, Mat4.invert(moveScratch, splitPlacements[s]));
  }

  /**
   * The segments moved since the layout (`isLayoutMoved`): their scales by their moves' largest scales, the cells built
   * again from the moved instances (`layoutCells`); not laid out again, the segments' data and the records kept (a
   * placement moved as a whole, the release of a drag)
   */
  function moveLayout() {
    MergedCullerCounts.moves += 1;
    for (let s = 0; s < segmentCount; ++s) {
      segmentScales[s] = splitScales[s] * Mat4.getMaxScaleOnAxis(getSegmentMove(s, moveSegment));
    }
    layoutCells();
  }

  /**
   * the levels' distance ranges for `lod` (`LodView.getRange`) into `levelRanges`, per level four floats (`uLevels`'
   * columns, then `uLevels2`'s)
   */
  const levelRanges = new Float32Array(MaxCullLevels * 4);
  const range: number[] = [0, 0, 0];
  /** levels `first` to `first + 3` of `levelRanges` into `cell` (`uLevels`, `uLevels2`) */
  function setLevelsMat(cell: ValueCell<Mat4>, first: number) {
    const m = cell.ref.value;
    for (let i = 0; i < 16; ++i) m[i] = levelRanges[first + i];
    ValueCell.update(cell, m);
  }
  function setLevelRanges(lod: LodView) {
    ValueCell.updateIfChanged(cellValues.uLevelSpread, lod.spread);
    levelRanges.fill(0);
    const lodLevels = merged.cullLevels()?.ref.value;
    for (let j = 0; j < levelCount; ++j) {
      LodView.getRange(lodLevels!, j, lod, range);
      levelRanges[j * 4] = range[0];
      levelRanges[j * 4 + 1] = range[1];
    }
    // as the levels' draws are told them (`uLodView`, `uLod.z`)
    const pixelLevels = (lodLevels?.pixelSize ?? 0) > 0;
    const perspective = lod.depthScale > 0;
    const x = !pixelLevels ? 1 : perspective ? 1 / lod.depthScale : 0;
    const y = pixelLevels && !perspective ? lod.pixelSize : 0;
    const view = Vec4.set(copyValues.uLodView.ref.value, x, y, perspective ? (lodLevels?.fade ?? 0) : 0, 0);
    ValueCell.update(copyValues.uLodView, view);
  }

  /** segment `s`'s first slot in a region and its instances (`InstanceCopySchema.segmentData`) into its row of `bases` */
  function writeSegmentBases(bases: Uint32Array, s: number) {
    const o = s * CullSegmentFloats;
    bases[o + 4] = regionBaseOf(s);
    bases[o + 6] = segments.instanceBases[s];
    bases[o + 7] = slotDeltas?.[s] ?? 0;
  }
  /**
   * per segment its invariant sphere, its first slot in a region and largest sphere's radius (`padding`: the largest
   * size times the size factor), its instances, its level scales (as `tSegment`'s) (`segmentData`): the rows as read
   * (`refreshSegments`), the first slots and instances as laid out
   */
  function getSegmentData() {
    const out = segmentRows.slice(0, segmentCount * CullSegmentFloats);
    const bases = new Uint32Array(out.buffer);
    for (let s = 0; s < segmentCount; ++s) writeSegmentBases(bases, s);
    return out;
  }

  /**
   * The clip objects cells and instances are culled by where they clip them whole (`getCullClipCount`), instances' centers
   * clipped too with instance clipping (`getInstanceClipCount`, the vertex stage's), after the segments in
   * `segmentData`; where they changed (or `force`, the buffer written anew) written, true
   */
  const getClipVersion = createCullClipVersion(values);
  let clipWritten = 0;
  function syncClip(force: boolean) {
    const version = getClipVersion();
    if (version === clipWritten && !force) return false;
    clipWritten = version;
    const count = getCullClipCount(values);
    if (count > 0) {
      const data = new Float32Array(count * ClipStorageVec4s * 4);
      packStorageClipObjects(values, data);
      segmentData.ref.value.write(data, segmentCount * CullSegmentFloats * 4);
    }
    ValueCell.updateIfChanged(cellValues.uClipObjectCount, count);
    ValueCell.updateIfChanged(cellValues.uClipBase, (segmentCount * CullSegmentFloats) / 4);
    ValueCell.updateIfChanged(copyValues.uClipInstance, getInstanceClipCount(values) > 0 ? 1 : 0);
    return true;
  }

  const getSegmentTable = () => (values as { tSegment?: ValueCell<{ array: Float32Array }> }).tSegment?.ref.value;

  /** holds the poses with the other objects of the same (`pose-sets.ts`), made with the first data read by slot */
  let holder: PoseHolder | undefined;
  /**
   * What the object has there, none where its data is its own: its segments' rows by number (`views` into them) as
   * written, and by segment its row's number, its part held (-1 without instances) and its first instance
   */
  let held:
    | {
        readonly rows: Float32Array;
        readonly views: ReturnType<typeof getCulledSegmentViews>;
        readonly numbers: Int32Array;
        readonly parts: Int32Array;
        readonly bases: Uint32Array;
      }
    | undefined;
  /** `MergedCuller.slotDeltas`, `slotsVersion` */
  let slotDeltas: Uint32Array | undefined;
  let slotsVersion = 0;

  /** `deltas` where they differ from those before: what is laid out by them written again */
  function setSlotDeltas(deltas: Uint32Array | undefined) {
    if (deltas === slotDeltas) return;
    if (deltas && slotDeltas && deltas.length === slotDeltas.length && deltas.every((d, s) => d === slotDeltas![s])) {
      return;
    }
    slotDeltas = deltas;
    slotsVersion += 1;
    const bases = new Uint32Array(segmentDataCopy!.buffer, segmentDataCopy!.byteOffset, segmentDataCopy!.length);
    for (let s = 0; s < segmentCount; ++s) writeSegmentBases(bases, s);
    segmentData.ref.value.write(segmentDataCopy!);
    writeWorkgroups();
    if (orderBuffer && identityOrder) writeOrder(orderBuffer, identityOrder);
  }

  /** the slots of what is held as the holder has them: in the rows, all written, and in what else is laid out by them */
  function syncHeldSlots() {
    const { rows, views, numbers, parts, bases } = held!;
    segmentOfSlot = undefined;
    const deltas = new Uint32Array(parts.length);
    for (let s = 0; s < parts.length; ++s) {
      if (parts[s] < 0) continue;
      deltas[s] = holder!.firsts[parts[s]] - bases[s];
      views.bits[numbers[s] * CulledSegmentVec4s * 4 + 11] = deltas[s];
    }
    holder!.data.write(rows, HeldRowsOffset);
    const version = slotsVersion;
    setSlotDeltas(deltas);
    // for the draws recorded by the slots before too
    if (data.ref.value !== holder!.data || version !== slotsVersion) ValueCell.update(data, holder!.data);
  }

  /** the poses of `layout` held with the other objects of the same, `rows` its segments' (`getCulledSegmentData`); whether they are */
  function holdPoses(layout: CulledDataLayout, rows: Float32Array) {
    if (!MergedCullerLimits.sharePoses || !layout.serial || !isBySegment(layout, segments)) return false;
    holder ??= createPoseHolder(compute, {
      expander: poseExpander!,
      runWriter: runWriter!,
      dispatchItems,
      onMove: (moved) => {
        if (moved) {
          dropSharedCells();
          syncHeldSlots();
          dataVersion += 1;
        } else {
          holder!.data.write(held!.rows, HeldRowsOffset);
          ValueCell.update(data, holder!.data);
          if (hasSharedCells) ValueCell.update(instanceCells, holder!.cells!);
        }
      },
    });
    if (!holder.hold(layout.poseSlots)) return false;
    // its set or parts others now
    dropSharedCells();

    const size = CulledSegmentVec4s * 4;
    const out = new Float32Array(holder.rowCount * size);
    const numbers = new Int32Array(segmentCount).fill(-1);
    const parts = new Int32Array(segmentCount).fill(-1);
    for (let s = 0, k = 0; s < segmentCount; ++s) {
      if (segments.instanceCounts[s] === 0) continue;
      parts[s] = k;
      numbers[s] = holder.numbers[k++];
      out.set(rows.subarray(s * size, (s + 1) * size), numbers[s] * size);
    }
    // its own let go
    if (!held) data.ref.value.destroy();
    const bases = Uint32Array.from(segments.instanceBases.slice(0, segmentCount));
    held = { rows: out, views: getCulledSegmentViews(out), numbers, parts, bases };
    syncHeldSlots();
    return true;
  }
  /** its data its own again */
  function releasePoses() {
    dropSharedCells();
    holder?.release();
    if (!held) return;
    held = undefined;
    segmentOfSlot = undefined;
    ValueCell.update(data, createBuffer(16, 'culled instance data'));
    setSlotDeltas(undefined);
  }
  /** `getSegmentOfSlot`'s, made as asked for: none since what is held or its slots changed */
  let segmentOfSlot: ((slot: number) => number) | undefined;
  function getSegmentOfSlot() {
    if (held && !segmentOfSlot) {
      const { parts } = held;
      const { firsts } = holder!;
      // the segments with instances by their first slot
      const of = Array.from(parts.keys()).filter((s) => parts[s] >= 0);
      of.sort((a, b) => firsts[parts[a]] - firsts[parts[b]]);
      const starts = of.map((s) => firsts[parts[s]]) as unknown as SortedArray;
      segmentOfSlot = (slot) => of[SortedArray.findPredecessorIndex(starts, slot + 1) - 1];
    }
    return segmentOfSlot;
  }

  /** `CulledDataLayout.serial` of its own data as written */
  let dataSerial = false;
  /**
   * the instances' data (`CulledData`), what the kernels and the culled programs read by index; `moved`: the segments'
   * scales were set by the move (`moveLayout`)
   */
  function syncInstances(moved = false, posesOnly = false) {
    if (!moved && !posesOnly) setSegmentScales();
    if (scalesSplit) {
      splitScales = segmentScales.slice();
      scalesSplit = false;
    }
    poseExpander ??= createCulledPoseExpander(compute);
    runWriter ??= createU32RunWriter(compute);
    const rows = getCulledSegmentData(segments, getSegmentTable());
    const layout = getDataLayout(values, segments, rows, instanceCount);
    if (holdPoses(layout, rows)) return;
    const wasHeld = !!held;
    releasePoses();
    writeCulledData(layout, data, ensure, poseExpander, runWriter, posesOnly && !wasHeld, dataSerial);
    dataSerial = layout.serial;
  }

  /** debug mode: what the raster split classifies by (`rasterized`), logged where it changed */
  let rasterInputsLogged = '';
  function logRasterInputs(raster: MergedRasterParams) {
    const data = getSegmentData();
    const range = (o: number) => {
      let min = Infinity;
      let max = -Infinity;
      for (let s = 0; s < segmentCount; ++s) {
        min = Math.min(min, data[s * CullSegmentFloats + o]);
        max = Math.max(max, data[s * CullSegmentFloats + o]);
      }
      return `${min.toFixed(2)}-${max.toFixed(2)}`;
    };
    const levels: string[] = [];
    for (let j = 0; j < Math.max(1, levelCount); ++j) {
      levels.push(`${levelRanges[j * 4].toFixed(1)}-${levelRanges[j * 4 + 1].toFixed(1)} x${range(8 + j)}`);
    }
    const text =
      `sphere raster split: ${JSON.stringify(raster)}, ${segmentCount} segments, invariant radius ${range(3)}, ` +
      `largest sphere ${range(5)}, levels (distances, scales) ${levels.join('; ')}`;
    if (text !== rasterInputsLogged) console.log(text);
    rasterInputsLogged = text;
  }

  // the keys as numbers in arrays kept, compared in place: a sync each update of the object (a clip's drag: each frame)
  // over thousands of members (the yeast cell's 5,639), not strings built of them all (1.2 ms a sync)
  let fixedScratch: Float64Array = new Float64Array(0);
  let layoutScratch: Float64Array = new Float64Array(0);
  const keyArray = (array: Float64Array, length: number): Float64Array =>
    array.length === length ? array : new Float64Array(length);
  /** the regions beside the levels' and the ghost's */
  const getRegionsKey = () => (rasterRegions ? 1 : 0) + (wantsCut() ? 2 : 0);
  /**
   * the layout key but what a move changes (the grids, the transforms, the bounds): what a moved layout keeps; written
   * into `out` (another array where its length differs)
   */
  const writeFixedKey = (out: Float64Array) => {
    const key = keyArray(out, 4 + members.length * 4);
    key[0] = values.instanceCount.ref.value;
    key[1] = segments.count;
    key[2] = getRegionsKey();
    // and the pattern the records of items with levels are of
    key[3] = (ghostRegion ? 1 : 0) + 2 * getItemLevel();
    for (let i = 0, o = 4, il = members.length; i < il; ++i, o += 4) {
      const m = members[i];
      key[o] = m.invariantBoundingSphere.ref.version;
      key[o + 1] = layoutCellsOf[i].drawCount.ref.value;
      key[o + 2] = layoutCellsOf[i].lodLevels?.ref.version ?? -1;
      // its first index or vertex, the records' (`layoutRegions`): a surface in the vertex arena extracted again into
      // another range of its triangles moves it with its count the same, its old range freed
      key[o + 3] = indexed ? segments.elementOffsets[i] : segments.drawBases[i];
    }
    return key;
  };
  /** what the cells and records are written from: the grids and the instances they split, the counts and the levels */
  const writeLayoutKey = (out: Float64Array) => {
    const fixed = 4 + members.length * 4;
    const key = keyArray(out, fixed + members.length * 3);
    fixedScratch = writeFixedKey(fixedScratch);
    key.set(fixedScratch);
    for (let i = 0, o = fixed, il = members.length; i < il; ++i, o += 3) {
      const m = members[i];
      key[o] = m.instanceGrid.ref.version;
      key[o + 1] = m.aTransform.ref.version;
      key[o + 2] = m.boundingSphere.ref.version;
    }
    return key;
  };
  const isSameKey = (a: Float64Array, b: Float64Array) => {
    if (a.length !== b.length) return false;
    for (let i = 0, il = a.length; i < il; ++i) if (a[i] !== b[i]) return false;
    return true;
  };
  const getFixedKey = () => (fixedScratch = writeFixedKey(fixedScratch));
  const getLayoutKey = () => (layoutScratch = writeLayoutKey(layoutScratch));
  let fixedKey: Float64Array = new Float64Array(0);
  const getInstanceVersions = () =>
    `${values.aTransform.ref.version},${values.instancePoses?.ref.version},${values.aInstance.ref.version},${values.aSegment.ref.version}`;
  /** none before the first layout */
  let layoutKey: Float64Array = new Float64Array(0);
  let instanceVersions = '';
  let transformVersion = -1;
  /** advanced where the layout or the instances changed: a dispatch culled with an older one is not current */
  let dataVersion = 0;
  /**
   * advanced with `dataVersion` but for the clip objects: what the records are predicted from (`predictRecords`: the
   * segments' bounds and scales, the object's transform, the regions), the clip not among it
   */
  let boundsVersion = 0;
  /** advanced with `boundsVersion` but for members' levels alone: what their drawn spheres are read by */
  let spheresVersion = 0;
  /** the merged values' `cullVersion` at the last sync: what the layout's key reads of the members moves it */
  let keyCullVersion = -1;
  /** whether nothing but members' cells differs from the last sync: the object's own the layout's key holds, its transform */
  const isObservedChange = () =>
    values.uObjectTransform.ref.version === transformVersion &&
    layoutKey[0] === values.instanceCount.ref.value &&
    layoutKey[1] === segments.count &&
    layoutKey[2] === getRegionsKey() &&
    layoutKey[3] === (ghostRegion ? 1 : 0) + 2 * getItemLevel() &&
    instanceVersions === getInstanceVersions();
  function sync(observedOnly = false) {
    // only observed cells changed and nothing the culling reads (a mark): the key over every member not read (6 cells a
    // member, a hover over 100k members a third of its frame)
    const cullVersion = merged.cullVersion.ref.value;
    const keep = observedOnly && layoutKey.length > 0 && cullVersion === keyCullVersion;
    keyCullVersion = cullVersion;
    const laidOut = layoutKey.length > 0;
    if (!keep && observedOnly && laidOut && isObservedChange() && takeLevelsChange()) {
      levelsLayout();
      dataVersion += 1;
      boundsVersion += 1;
      return;
    }
    const key = keep ? layoutKey : getLayoutKey();
    const layoutChanged = !keep && !isSameKey(key, layoutKey);
    if (!keep) seenChanges.set(merged.memberChanges);
    // the members' levels changed alone (which of a member's is drawn where, as a finer one is made or let go): the
    // segments' rows and the records again, not the cells nor the instances' data (every instance's, for a member's)
    const levelsOnly = layoutChanged && laidOut && isLevelsChange(key);
    // a placement moved as a whole (grids moved from those split): the cells moved, not split again
    const moved = layoutChanged && !levelsOnly && laidOut && isLayoutMoved();
    // the poses changed alone: the cells built again, the regions and the rest of the data kept
    const posesOnly = layoutChanged && !levelsOnly && !moved && laidOut && isPosesChange();
    if (layoutChanged) {
      layoutKey = key.slice();
      if (levelsOnly) {
        fixedKey = getFixedKey().slice();
        levelsLayout();
      } else if (moved) moveLayout();
      else if (posesOnly) posesLayout();
      else {
        fixedKey = getFixedKey().slice();
        syncLayout();
      }
    }
    syncTransform();
    const versions = getInstanceVersions();
    if ((layoutChanged && !levelsOnly) || versions !== instanceVersions) {
      instanceVersions = versions;
      syncInstances(moved, posesOnly);
      dataVersion += 1;
      boundsVersion += 1;
      spheresVersion += 1;
    } else if (levelsOnly) {
      dataVersion += 1;
      boundsVersion += 1;
    }
  }
  /**
   * The object's transient transform (a drag's frame): two uniforms the kernels move each sphere by, not the layout.
   * Taken by a dispatch too: written without an update of the object, its lists were of no view (`view`), so not drawn
   */
  function syncTransform() {
    const transform = values.uObjectTransform;
    if (transform.ref.version === transformVersion) return;
    transformVersion = transform.ref.version;
    ValueCell.update(
      cellValues.uObjectTransform,
      Mat4.copy(cellValues.uObjectTransform.ref.value, transform.ref.value),
    );
    ValueCell.update(cellValues.uObjectScale, Mat4.getMaxScaleOnAxis(transform.ref.value));
    dataVersion += 1;
    boundsVersion += 1;
    spheresVersion += 1;
  }
  /**
   * A region turned on (`turnOn`: the raster's, the ghost's): the regions laid out again (`layoutRegions`) where the
   * layout is otherwise current, not the cells nor the instances' data; else all of it (`sync`)
   */
  function setRegions(turnOn: () => void) {
    const current = isSameKey(getLayoutKey(), layoutKey);
    turnOn();
    if (!current) {
      sync();
      return;
    }
    layoutKey = getLayoutKey().slice();
    fixedKey = getFixedKey().slice();
    layoutRegions();
    dataVersion += 1;
    boundsVersion += 1;
    spheresVersion += 1;
  }

  sync();
  // compiled from now on: a frame waiting for what is pending waits for them, nothing drawn meanwhile (but for the
  // sphere raster alone: culled on the CPU)
  getKernels();

  const setPlane = (cell: ValueCell<Vec4>, plane: Plane3D) => {
    const v = cell.ref.value;
    Vec4.set(v, plane.normal[0], plane.normal[1], plane.normal[2], plane.constant);
    ValueCell.update(cell, v);
  };

  /**
   * What the last dispatch culled: the view (`LodView.version`, 0 none), the object's own distance range (`uLod`'s
   * version), its data (`dataVersion`, its levels' too) and the pyramid (`culledAgainst`); while they are the same its
   * regions' indices and records are current (a still camera culls nothing again, once tested against settled levels: a
   * second phase alone does not end it here, its first's leaving more to draw)
   */
  let dispatchedView = 0;
  let dispatchedRange = -1;
  let dispatchedData = -1;
  /** the last cull's kind of view */
  let dispatchedKind: CullKind = 'frame';
  const culledAgainst = createCulledAgainst();
  /** whether the last dispatch was of the view of `lod`, whatever the data */
  const isDispatchedView = (lod: LodView) =>
    lod.version > 0 && lod.version === dispatchedView && values.uLod.ref.version === dispatchedRange;
  /** the object's own range as distances, of a dispatch */
  const ownRange: [number, number] = [0, 0];

  /** the levels' lists, then the raster regions' where there are; `levelLists` the levels' of them (the same lists) */
  let lists: MultiDrawBaseData[] = [];
  let levelLists: MultiDrawBaseData[] = [];
  /** with classes the first lists of `lists`, those of the segments' records; after them a list a level of its classes */
  let segmentLists: MultiDrawBaseData[] = [];
  let classLists: MultiDrawBaseData[] = [];
  /** the cut copies' (`getCutLists`), a level each, and with classes those of its classes */
  let cutLists: MultiDrawBaseData[] = [];
  let cutClassLists: MultiDrawBaseData[] = [];
  let allCutLists: MultiDrawBaseData[] = [];
  let listsLevels: readonly MultiDrawBaseData[] | undefined;
  let listsKey = '';

  /**
   * A still camera culls nothing again (`isDispatched`), so its records stay: read back once, as its next frame is drawn
   * or once it rested (`createViewRest`), each list then draws only those with instances. A draw costs whether it draws
   * or not, outside the GPU's timers: with thousands of units and levels, most of them empty (the raster's instances are
   * in its regions), the larger part of a frame. Any dispatch or new lists restore all records
   */
  let recordsGeneration = 0;
  let recordsRead = -1;
  let recordsCompact = false;
  let recordsVersion = 0;
  let dispatchVersion = 0;
  /**
   * The records a dispatch can fill, per list (the levels', then the raster regions', the cut copies') and segment, then
   * the cut copies' per level and class: without those the segment's bounds rule out, so that a moving camera does not
   * issue them either (`predictRecords`)
   */
  let predicted = new Uint8Array(0);
  /** the first of the cut copies' in `predicted` */
  const getPredictedCuts = () => (rasterRegions ? 2 : 1) * Math.max(1, levelCount) * segmentCount;
  const getPredictedSize = () => {
    const levels = Math.max(1, levelCount);
    return getPredictedCuts() + (cutRegions ? levels * (segmentCount + levelClasses) : 0);
  };
  /** each segment's bounds with the object's transient transform (`getDrawnBoundingSphere`, cached per segment) */
  const segmentBounds: DrawnBoundsValues[] = members.map((m) => ({
    boundingSphere: m.boundingSphere,
    uObjectTransform: values.uObjectTransform,
  }));
  let predictedNext = new Uint8Array(0);
  /** the `boundsVersion` the records were last predicted with */
  let predictedBounds = -1;
  /** and whether clip objects may cut copies then */
  let predictedClipped = false;
  /**
   * the segments' drawn bounds (`segmentBounds`) packed, center and radius each, read again where `spheresVersion`
   * moved: a moving camera's predictions read them, not each segment's cells (100k segments: most of a rotating frame)
   */
  let drawnSpheres = new Float64Array(0);
  let drawnSpheresVersion = -1;
  function getDrawnSpheres() {
    if (drawnSpheresVersion === spheresVersion && drawnSpheres.length === segmentCount * 4) return drawnSpheres;
    drawnSpheresVersion = spheresVersion;
    if (drawnSpheres.length !== segmentCount * 4) drawnSpheres = new Float64Array(segmentCount * 4);
    for (let s = 0, o = 0; s < segmentCount; ++s, o += 4) {
      const { center, radius } = getDrawnBoundingSphere(segmentBounds[s]);
      drawnSpheres[o] = center[0];
      drawnSpheres[o + 1] = center[1];
      drawnSpheres[o + 2] = center[2];
      drawnSpheres[o + 3] = radius;
    }
    return drawnSpheres;
  }
  function setListRecords() {
    recordsVersion += 1;
    classesChanged = false;
    // those of a class some segment is of, whatever the view: a draw without instances a few at most, the same list
    // from frame to frame
    for (let j = 0; j < classLists.length; ++j) {
      const l = classLists[j];
      const records = [];
      for (let c = 0; c < levelClasses; ++c) if (usedClasses[j * levelClasses + c]) records.push(c);
      l.count = records.length;
      l.indirect = { ...l.indirect!, records: new Uint32Array(records), recordsVersion };
    }
    segmentLists.forEach((l, k) => setPredictedRecords(l, k * segmentCount, segmentCount));
    const cuts = getPredictedCuts();
    cutLists.forEach((l, j) => setPredictedRecords(l, cuts + j * segmentCount, segmentCount));
    const ofClasses = cuts + cutLists.length * segmentCount;
    cutClassLists.forEach((l, j) => setPredictedRecords(l, ofClasses + j * levelClasses, levelClasses));
  }
  /** the records of `l`: those of the `count` in `predicted` from `first` on */
  function setPredictedRecords(l: MultiDrawBaseData, first: number, count: number) {
    const records = new Uint32Array(count);
    let n = 0;
    for (let i = 0; i < count; ++i) if (predicted[first + i]) records[n++] = i;
    l.count = n;
    l.indirect = { ...l.indirect!, records: records.subarray(0, n), recordsVersion };
  }
  function setSegmentScales() {
    if (segmentScales.length !== segmentCount) segmentScales = new Float32Array(segmentCount);
    for (let s = 0; s < segmentCount; ++s) {
      const member = members[s] as unknown as TransformValues;
      const transform = member.aTransform.ref.version;
      const poses = member.instancePoses?.ref.version ?? -1;
      const count = member.instanceCount.ref.value;
      let kept = memberScales.get(member);
      if (!kept || kept.transform !== transform || kept.poses !== poses || kept.count !== count) {
        // the member's own transforms (the merged object's are its members' as parts), by their encoding
        kept = { transform, poses, count, scale: InstanceTransforms.getMaxScaleOfAll(getObjectTransforms(member)) };
        memberScales.set(member, kept);
      }
      segmentScales[s] = kept.scale;
    }
  }
  /**
   * From each segment's bounds, which hold its instances' spheres: conservative (a margin for the kernels' 32-bit
   * floats), the kernels decide per cell and instance. A record is left out where the bounds lie outside the frustum or
   * the level's range, and a level's where all the instances go to the raster (`rasterized` holds at their nearest
   * point, and so further away); a cut copies' where the near plane is not within the bounds nor within a copy of the
   * level's range (`isClipped`: cut anywhere). False where nothing changed
   */
  function predictRecords(
    cameraPlane: Plane3D,
    frustum: Frustum3D,
    raster: MergedRasterParams | undefined,
    isClipped: boolean,
  ) {
    const levels = Math.max(1, levelCount);
    const size = getPredictedSize();
    const cuts = getPredictedCuts();
    const nearPlane = frustum[Frustum3D.PlaneIndex.Near];
    // its distance from the camera's, any where they are not parallel (the levels' frozen)
    const isParallel = Vec3.dot(cameraPlane.normal, nearPlane.normal) > 1 - 1e-6;
    const near = isClipped || !isParallel ? Infinity : cameraPlane.constant - nearPlane.constant;
    if (predictedNext.length !== size) predictedNext = new Uint8Array(size);
    const next = predictedNext.fill(0);
    const segmentInfo = segmentDataCopy!;
    const objectScale = cellValues.uObjectScale.ref.value;
    const spread = cellValues.uLevelSpread.ref.value;
    const c = [0, 0, 0];
    // as drawn: moved by the object's transient transform
    const spheres = getDrawnSpheres();
    for (let s = 0; s < segmentCount; ++s) {
      c[0] = spheres[s * 4];
      c[1] = spheres[s * 4 + 1];
      c[2] = spheres[s * 4 + 2];
      const r = spheres[s * 4 + 3] * 1.001 + 1e-3;
      let inside = true;
      for (let i = 0; i < 6 && inside; ++i) {
        const { normal, constant } = frustum[i as 0];
        inside = normal[0] * c[0] + normal[1] * c[1] + normal[2] * c[2] + constant >= -r;
      }
      if (!inside) continue;
      const n = cameraPlane.normal;
      const d = n[0] * c[0] + n[1] * c[1] + n[2] * c[2] + cameraPlane.constant;
      // the most a copy at the near plane reaches past it, below 0 none there
      const reach = 2.01 * segmentInfo[s * CullSegmentFloats + 3] * segmentScales[s] * objectScale;
      const mayCut = cutRegions && (isClipped || Plane3D.distanceToPoint(nearPlane, c as unknown as Vec3) <= r);
      for (let j = 0; j < levels; ++j) {
        const min = levelCount ? levelRanges[j * 4] : -Infinity;
        const max = levelCount ? levelRanges[j * 4 + 1] : Infinity;
        // the coarsest level's takes those of the others' without room (`CulledRegionAnyLevel`)
        if (!(packed && j === levels - 1) && !mayReachLevel(d, r, min, max, spread)) continue;
        let toRaster = false;
        if (raster) {
          next[(levels + j) * segmentCount + s] = 1;
          const o = s * CullSegmentFloats;
          const largest =
            segmentInfo[o + 5] *
            segmentScales[s] *
            objectScale *
            segmentInfo[o + 8 + Math.min(j, MaxCullLevels - 1)] *
            1.001;
          // the level's least distance an instance of it is at (`rasterized`); the near test by the raster's plane
          // (those without room in their own level's region nearer than it)
          const nearest =
            packed && j === levels - 1 ? Math.max(d - r, 0) : Math.max(d - r, min / getLevelSpreadMost(spread));
          const pl = raster.plane;
          const own = (pl ? pl.normal[0] * c[0] + pl.normal[1] * c[1] + pl.normal[2] * c[2] + pl.constant : d) - r;
          toRaster = segmentInfo[o + 3] > 0 && own - largest > raster.near && isRasterSize(raster, largest, nearest);
        }
        // a level without triangles: one its member has no use for (an empty range) or whose surface has no room
        if (segmentLeveled[s] && segmentLevelCounts[s * MaxCullLevels + j] === 0) continue;
        const ofClass = hasClasses ? segmentClasses[j * segmentCount + s] : -1;
        if (mayCut && (min <= (near + reach) * getLevelSpreadMost(spread) || (packed && j === levels - 1))) {
          next[cuts + (ofClass < 0 ? j * segmentCount + s : levels * segmentCount + j * levelClasses + ofClass)] = 1;
        }
        // its class's draw its own
        if (ofClass >= 0) continue;
        if (!toRaster) next[j * segmentCount + s] = 1;
      }
    }
    let same = next.length === predicted.length;
    for (let i = 0; same && i < next.length; ++i) same = next[i] === predicted[i];
    if (same) return false;
    predictedNext = predicted;
    predicted = next;
    return true;
  }
  function restoreRecords() {
    recordsGeneration += 1;
    if (!recordsCompact) return;
    recordsCompact = false;
    setListRecords();
  }
  function compactRecords() {
    if (recordsRead === recordsGeneration || recordsCompact || lists.length === 0) return;
    recordsRead = recordsGeneration;
    const generation = recordsGeneration;
    args.ref.value
      .readAsync(0, undefined, true)
      .then((data) => {
        if (generation !== recordsGeneration) return;
        const args = new Uint32Array(data);
        for (const l of [...lists, ...allCutLists]) {
          const { indexed, byteOffset } = l.indirect!;
          const count = classLists.includes(l) || cutClassLists.includes(l) ? levelClasses : segmentCount;
          const words = (indexed ? IndirectRecordBytes.indexed : IndirectRecordBytes.vertex) / 4;
          const records = new Uint32Array(count);
          let n = 0;
          for (let s = 0; s < count; ++s) if (args[byteOffset / 4 + s * words + 1] > 0) records[n++] = s;
          l.count = n;
          l.indirect = { ...l.indirect!, records: records.subarray(0, n), recordsVersion: recordsVersion + 1 };
        }
        recordsCompact = true;
        recordsVersion += 1;
      })
      // the full lists stay: the same image
      .catch(() => {});
  }
  const rest = createViewRest(compactRecords);

  /** the level of a ghost's list of items, one for all its segments: the far region's the last (`getGhostLevel`) */
  const getGhostItemLevel = (far: boolean) =>
    far ? Math.max(1, levelCount) - 1 : getGhostLevel(itemLevels?.patterns, Math.max(1, levelCount));
  /** the uniforms of the ghost's lists: their level at every distance */
  const ghostLod = [ValueCell.create(Vec4()), ValueCell.create(Vec4())];
  const ghostLodLevel = [ValueCell.create(0), ValueCell.create(0)];
  function getGhostList(levels: readonly MultiDrawBaseData[], region: number): MultiDrawBaseData {
    const j = getGhostItemLevel(region > 0);
    const level = levels[Math.min(j, levels.length - 1)];
    const lodLevels = merged.cullLevels()?.ref.value;
    let uniforms: MultiDrawBaseData['uniforms'] = [];
    if (levelCount > 0 && lodLevels && level?.uniforms.length) {
      const lod = ghostLod[region];
      const lodLevel = ghostLodLevel[region];
      ValueCell.update(lod, Vec4.set(lod.ref.value, 0, Number.MAX_VALUE, 0, lodLevels[j][3]));
      // each segment at its own level, items at their list's
      const own = region > 0 ? GhostFarLevel : GhostNearLevel;
      ValueCell.updateIfChanged(lodLevel, itemLevels ? Math.min(j, MaxCullLevels - 1) : own);
      uniforms = level.uniforms.map(([name, cell]) =>
        name === 'uLod' ? ['uLod', lod] : name === 'uLodLevel' ? ['uLodLevel', lodLevel] : [name, cell],
      );
    }
    return {
      firsts: EmptyInt,
      counts: EmptyInt,
      offsets: EmptyInt,
      instanceCounts: EmptyInt,
      baseVertices: EmptyInt,
      baseInstances: EmptyUint,
      count: segmentCount,
      uniforms,
      indirect: { buffer: args.ref.value, byteOffset: (ghostIndex + region) * segmentCount * stride, indexed },
      // its records its level's (`writeRecord`)
      itemList: j,
    };
  }

  /** a phase's kernels, in an open pass: the cells tested, the instances (of many by their groups), the records */
  function dispatchCull(k: readonly ComputeKernel[], records: number) {
    dispatchItems(k[0], cellCount);
    if (groups.count > 0) groups.dispatch(k[1], MergedCullerLimits.maxWorkgroupsPerDimension, dispatchItems);
    else dispatchItems(k[1], instanceCount);
    dispatchItems(k[2], records);
  }

  const isoClass = ValueCell.create(1);
  /** what the lists are laid out by (`buildLists`) */
  const getListsKey = () =>
    `${segmentCount},${levelCount},${args.ref.value.id},${rasterRegions},${hasClasses && regionCount},${cutRegions && argsBytes}`;
  function buildLists(levels: readonly MultiDrawBaseData[], key: string) {
    restoreRecords();
    listsLevels = levels;
    listsKey = key;
    const n = Math.max(1, levelCount);
    const list = (level: MultiDrawBaseData, k: number): MultiDrawBaseData => ({
      firsts: EmptyInt,
      counts: EmptyInt,
      offsets: EmptyInt,
      instanceCounts: EmptyInt,
      baseVertices: EmptyInt,
      baseInstances: EmptyUint,
      count: segmentCount,
      uniforms: level.uniforms,
      indirect: { buffer: args.ref.value, byteOffset: k * segmentCount * stride, indexed },
      // a raster list as its level's
      itemList: k % n,
    });
    levelLists = levels.slice(0, n).map((level, j) => list(level, j));
    lists = rasterRegions ? [...levelLists, ...levelLists.map((level, j) => list(level, n + j))] : levelLists;
    segmentLists = lists;
    if (hasClasses) {
      const byteOffset = regionCount * segmentCount * stride;
      const bytes = levelClasses * classStride;
      classLists = levelLists.map((level, j) => ({
        ...level,
        uniforms: [...level.uniforms, ['uIsoClass', isoClass]],
        indirect: { buffer: args.ref.value, byteOffset: byteOffset + j * bytes, indexed: hasItemClasses },
      }));
      levelLists = [...levelLists, ...classLists];
      lists = [...lists, ...classLists];
    }
    const cut = (l: MultiDrawBaseData): MultiDrawBaseData => {
      const { indirect } = l;
      return { ...l, indirect: { ...indirect!, byteOffset: indirect!.byteOffset + argsBytes } };
    };
    cutLists = cutRegions ? segmentLists.slice(0, n).map(cut) : [];
    cutClassLists = cutRegions && hasClasses ? classLists.map(cut) : [];
    allCutLists = [...cutLists, ...cutClassLists];
    if (predicted.length === getPredictedSize()) setListRecords();
  }
  /** the lists of the second phase's records alone, by those of all */
  function toSecondLists(of: readonly MultiDrawBaseData[]) {
    const buffer = secondArgs.ref.value;
    // a list's second the same object each frame (its fields the list's now): a level's draw block is made once a
    // level object (WebGPU's), a new one a frame would leave one behind each frame
    return of.map((l) => {
      let second = secondListOf.get(l);
      if (second) Object.assign(second, l);
      else secondListOf.set(l, (second = { ...l }));
      second.indirect = { ...l.indirect!, buffer };
      return second;
    });
  }

  return {
    kernels: MergedCullKernels,
    values: culledValues,
    get identityBase() {
      return orderBuffer ? 0 : indices.ref.value.byteLength / 4;
    },
    get slotDeltas() {
      return orderBuffer ? undefined : slotDeltas;
    },
    get slotsVersion() {
      return slotsVersion;
    },
    getSegmentOfSlot,
    setIdentityOrder,
    bindRegions: (regions) => {
      if (isOrderBound !== regions) return;
      isOrderBound = !regions;
      bindIndices();
    },
    sync,
    get dataVersion() {
      return dataVersion;
    },
    get view() {
      const isSame =
        dispatchedData === dataVersion &&
        dispatchedRange === values.uLod.ref.version &&
        transformVersion === values.uObjectTransform.ref.version &&
        clipWritten === getClipVersion();
      return isSame ? dispatchedView : 0;
    },
    readCulledGroups: async () => (groups.count > 0 ? groups.readListed() : undefined),
    areKernelsReady: () => getKernels(),
    nearest: tellsNearest
      ? {
          get version() {
            return dispatchVersion;
          },
          get range() {
            return { buffer: nearest.ref.value, byteOffset: 0, byteLength: segmentCount * 4 };
          },
          getDistances: (data) => getNearestDistances(new Uint32Array(data)),
        }
      : undefined,
    dispatch: (
      cameraPlane,
      frustum,
      lod,
      pyramid,
      raster,
      batch,
      ghost = false,
      _twoPhase = false,
      shared?,
      kind = getCullKind(lod, !!shared),
    ) => {
      if (instanceCount === 0) return false;
      if (raster && !rasterRegions) setRegions(() => (rasterRegions = true));
      if (ghost && !ghostRegion) setRegions(() => (ghostRegion = true));
      if (growPending) setRegions(() => {});
      syncTransform();
      const ghostChanged = ghost !== ghostDispatched;
      // clipped instances culled: a change of the clip objects culls again
      if (syncClip(false)) dataVersion += 1;
      secondPending = false;
      secondDispatched = false;
      const rasterChanged =
        copyValues.uRasterRadius.ref.value !== (raster?.radius ?? 0) ||
        copyValues.uRasterScale.ref.value !== (raster?.scale ?? 0) ||
        copyValues.uRasterNear.ref.value !== (raster?.near ?? 0) ||
        !isSamePlane(copyValues.uRasterPlane.ref.value, raster?.plane ?? cameraPlane) ||
        copyValues.uRasterOrtho.ref.value !== (raster?.ortho ? 1 : 0);
      const isView = isDispatchedView(lod);
      if (isView && dispatchedData === dataVersion && !rasterChanged && !ghostChanged && culledAgainst.holds(pyramid)) {
        compactRecords();
        return true;
      }
      if (!getKernels()) return false;
      const [min, max] = getLodDistances(values.uLod.ref.value as Vec4, lod.layerScale, ownRange);
      setLevelRanges(lod);
      dispatchedKind = kind;
      countReads.turn(kind);
      restoreRecords();
      // the prediction of the last dispatch kept where only the clip objects changed since (a cut moved: its
      // inputs are the view, the levels, the raster and the bounds), a pass over every segment and level skipped
      const isClipped = cutRegions && getCullClipCount(values) > 0;
      const predictedCurrent =
        isView &&
        !rasterChanged &&
        !classesChanged &&
        predictedBounds === boundsVersion &&
        predictedClipped === isClipped;
      if (!predictedCurrent && (predictRecords(cameraPlane, frustum, raster, isClipped) || classesChanged)) {
        setListRecords();
      }
      predictedBounds = boundsVersion;
      predictedClipped = isClipped;
      dispatchVersion += 1;
      ValueCell.updateIfChanged(copyValues.uRasterRadius, raster?.radius ?? 0);
      ValueCell.updateIfChanged(copyValues.uRasterScale, raster?.scale ?? 0);
      ValueCell.updateIfChanged(copyValues.uRasterNear, raster?.near ?? 0);
      setRasterPlane(copyValues.uRasterPlane, raster?.plane ?? cameraPlane);
      ValueCell.updateIfChanged(copyValues.uRasterOrtho, raster?.ortho ? 1 : 0);
      rasterDispatched = !!raster;
      ghostDispatched = ghost;
      ValueCell.updateIfChanged(cellValues.uGhostRegion, ghost ? ghostIndex : 0);
      if (isDebugMode && raster) logRasterInputs(raster);
      culledAgainst.set(pyramid);
      setHiZValues(cellValues, pyramid, emptyHiZ);
      setPlane(cellValues.uPlane0, frustum[0]);
      setPlane(cellValues.uPlane1, frustum[1]);
      setPlane(cellValues.uPlane2, frustum[2]);
      setPlane(cellValues.uPlane3, frustum[3]);
      setPlane(cellValues.uPlane4, frustum[4]);
      setPlane(cellValues.uPlane5, frustum[5]);
      setPlane(cellValues.uCameraPlane, cameraPlane);
      setLevelsMat(cellValues.uLevels, 0);
      setLevelsMat(cellValues.uLevels2, 16);
      const hasLod = min !== 0 || max !== 0;
      ValueCell.update(cellValues.uLodRange, Vec4.set(cellValues.uLodRange.ref.value, min, max, hasLod ? 1 : 0, 0));

      const records = recordCount;
      const k = kernels!;
      // the cells built first where laid out since (`layoutCells`)
      const builder = cellsPending ? cellBuilder! : undefined;
      if (builder) {
        const grid = placeCells();
        const groupSpheres = groups.count > 0 ? groups.spheres : undefined;
        const cells = { instanceCells, isShared: hasSharedCells, cellSpheres, groupSpheres };
        builder.set(grid, { instanceCount, workgroupBase, segmentData, data, ...cells });
      }
      const clear = () => {
        builder?.clear();
        counters.ref.value.clear(0, records * 4 * (cutRegions ? 2 : 1));
        if (tellsNearest) nearest.ref.value.clear(0, segmentCount * 4);
      };
      const dispatches = () => {
        builder?.dispatch(dispatchItems);
        dispatchCull(k, records);
      };
      if (batch) {
        batch.clears.push(clear);
        batch.dispatches.push(dispatches);
      } else {
        clear();
        compute.beginComputePass({ label: 'merged cell culling' });
        dispatches();
        compute.endComputePass();
      }
      dispatchedView = lod.version;
      dispatchedRange = values.uLod.ref.version;
      dispatchedData = dataVersion;
      rest.note();
      // without a pyramid the first phase left out nothing occluded
      secondPending = !!pyramid;
      offerCounts(kind);
      return true;
    },
    get secondPending() {
      return secondPending;
    },
    get ghostDispatched() {
      return ghostDispatched;
    },
    getGhostLists: (levels) => {
      if (!ghostLists || ghostListsLevels !== levels || ghostListsArgs !== args.ref.value) {
        ghostListsLevels = levels;
        ghostListsArgs = args.ref.value;
        ghostLists = ghostFar ? [getGhostList(levels, 0), getGhostList(levels, 1)] : [getGhostList(levels, 0)];
      }
      return ghostLists;
    },
    dispatchSecond: (pyramid, batch) => {
      if (!secondPending) return false;
      secondPending = false;
      if (!pyramid || !kernels) return false;
      setHiZValues(cellValues, pyramid, emptyHiZ);
      const records = recordCount;
      const k = kernels;
      // the phase a uniform the kernels write when dispatched
      const dispatches = () => {
        ValueCell.updateIfChanged(uPhase, 1);
        dispatchCull(k, records);
        ValueCell.updateIfChanged(uPhase, 0);
      };
      if (batch) {
        batch.dispatches.push(dispatches);
      } else {
        compute.beginComputePass({ label: 'merged cell culling, second phase' });
        dispatches();
        compute.endComputePass();
      }
      secondDispatched = true;
      // both phases' now
      offerCounts(dispatchedKind);
      return true;
    },
    get secondDispatched() {
      return secondDispatched;
    },
    getClassIndices: (list) => (classLists.includes(list) ? indices.ref.value : undefined),
    getSecondLists: (levels, withRaster = true) => {
      const key = getListsKey();
      if (levels !== listsLevels || key !== listsKey) buildLists(levels, key);
      return toSecondLists(withRaster ? lists : levelLists);
    },
    getCutLists: (levels, second = false) => {
      // (with a clipping layer the cull clips by no clip object: which copies one cuts it does not know)
      const isClipUnread = !!values.dClipObjects.ref.value && getCullClipCount(values) === 0;
      if (!cutRegions || isClipUnread) return undefined;
      const key = getListsKey();
      if (levels !== listsLevels || key !== listsKey) buildLists(levels, key);
      return second ? toSecondLists(allCutLists) : allCutLists;
    },

    getLists: (levels, withRaster = true) => {
      // the raster regions too where they exist and the raster does not draw them (another view, not ready); the
      // levels' lists the same objects either way, so that their draws (and recordings of them) stay the same
      const key = getListsKey();
      if (levels !== listsLevels || key !== listsKey) buildLists(levels, key);
      return withRaster ? lists : levelLists;
    },
    getRasterInput: () => {
      if (!rasterRegions || !rasterDispatched) return undefined;
      const levels = Math.max(1, levelCount);
      let leastChunks = 0;
      for (let s = 0; s < segmentCount; ++s) {
        leastChunks += getLeastChunks(layoutRecords, words, s, segmentCount, levels) * segments.instanceCounts[s];
      }
      return {
        indices: indices.ref.value,
        data: data.ref.value,
        records: args.ref.value,
        secondRecords: secondArgs.ref.value,
        get secondDispatched() {
          return secondDispatched;
        },
        recordWords: words,
        levels,
        levelCount,
        lodLevels: merged.cullLevels()?.ref.value,
        instanceCount,
        segmentCount,
        chunkCapacity,
        leastChunks,
        dispatchVersion,
        recordBase: levels * segmentCount,
      };
    },
    get recordsCompact() {
      return recordsCompact;
    },
    get recordsVersion() {
      return recordsVersion;
    },
    destroy: () => {
      rest.destroy();
      countReads.destroy();
      if (kernels) for (const k of kernels) k.destroy();
      cellBuilder?.destroy();
      groups.destroy();
      dropSharedCells();
      holder?.release();
      poseExpander?.destroy();
      runWriter?.destroy();
      orderBuffer?.destroy();
      emptyHiZ.destroy();
      const cells = [
        instanceCells,
        segmentData,
        cellSpheres,
        cellLevels,
        counters,
        args,
        secondArgs,
        indices,
        data,
        nearest,
      ];
      for (const cell of cells) cell.ref.value.destroy();
    },
  };
}
