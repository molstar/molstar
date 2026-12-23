/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ClassCount } from '../drawn-levels.js';
import { UserTiming } from '@molstar/core/task/util/user-timing';
import { ValueCell } from '@molstar/core/util';
import { Mat4 } from '@molstar/core/math/linear-algebra/3d/mat4';
import { Vec4 } from '@molstar/core/math/linear-algebra/3d/vec4';
import { Quat } from '@molstar/core/math/linear-algebra/3d/quat';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import type { Frustum3D } from '@molstar/core/math/geometry/primitives/frustum3d';
import type { Plane3D } from '@molstar/core/math/geometry/primitives/plane3d';
import type { ComputeContext, ComputeKernel, StorageBuffer } from '../compute.js';
import type { GraphicsResources } from '../context.js';
import {
  getIsoClassTriangles,
  AutoItemClass,
  getItemClassSizes,
  IsoClasses,
  MaxCullLevels,
  type OcclusionPyramid,
} from '../compute/cell-cull.js';
import {
  getBand,
  createPagedCuller,
  PagedCullArgsKernel,
  PagedCullArgsSchema,
  type PagedCullChanges,
  PagedCullKernels,
  type PagedCuller,
  type PagedCullSource,
  type PagedCullView,
  PagedPerParticleMembers,
  PagedRecordWords,
} from '../compute/paged-cull.js';
import { IndirectRecordBytes, type MultiDrawBaseData } from '../render-item.js';
import { getGhostLevel, getItemListPattern, getPatternDrawCount, type ItemIndexPattern } from '../quad-indices.js';
import {
  getGhostLevels,
  GhostFarLevel,
  GhostNearLevel,
  LevelSpreadMost,
  type LodLevelsValue,
  LodView,
} from '../renderable.js';
import { getLodLevelsBase } from '../lod-pixels.js';
import {
  getStageRowClass,
  getStageRowObject,
  isStageAnchor,
  MemberCountMask,
  MemberInfo,
  PagedMemberRowWords,
  PagedStageRowWords,
  StageByMask,
  StageByShift,
  StageClassMask,
  StageClassShift,
  StageFlags,
  StageObject,
  StoreClasses,
} from '../compute/paged-stages.js';
import {
  createStageMaking,
  getPredictedRadius,
  getStoreStageRows,
  isSameRowScale,
  PagedStageTimes,
  setStageRowsMade,
  type StageRowsPart,
  type StoreStageRows,
} from './paged-stage-rows.js';
import {
  CulledPagedFlag,
  type CulledSegmentViews,
  CulledSegmentVec4s,
  getCulledSegmentData,
  getCulledSegmentViews,
  writeCulledSegmentRow,
} from '../culled-data.js';
import { ClipStorageVec4s, getCullClipCount, getInstanceClipCount, packStorageClipObjects } from '../clip-storage.js';
import type { DataArray } from './util.js';
import type { CulledValues, Merged, MergedInstanceSource, MergeRecord } from './merged.js';
import {
  isRasterSize,
  mayReachLevel,
  type MergedCuller,
  MergedCullerLimits,
  getLeastChunks,
  getLeastChunksOfSlots,
  type MergedRasterInput,
  type MergedRasterParams,
} from './merged-culler.js';

// The culler of a merged object of a page store (`MergedInstanceSource.paged`): its instances'
// poses composed on the GPU as their pages are written, culled each frame into regions of their store indices by
// member and level (`paged-cull.ts`), a draw record a level and segment whose instance count and first instance a
// kernel writes from the regions (`paged-cull-args`). The poses a page store's `CulledData` (`CulledPagedFlag`: its
// header and segments, then a pose a store index), what the culled programs (`dCulledPaged`, a pose by the index at
// `instance_index`) and the sphere raster read, as the merged culler's. The records' blocks: the levels',
// the raster's (the levels' again, with its split), the ghost's. Nothing of the instances on the CPU: a view of its
// own culled on the GPU too (`Renderable.prepareCullView`), into the same buffers (the next frame's view culled again).

/**
 * How often a store's objects asked for a view's cull, how often one ran (a view of several objects once), how often
 * the stage rows were made (a member's levels changed, not a page written) and how often their stages' made flags
 * were written (a stage made or let go), and the stages the rows last made draw by class: for tests
 */
export const PagedShareCounts = { asked: 0, culled: 0, rows: 0, made: 0, classed: 0 };

/** a moving view's draws told to a source's owner this often at most (`MergedInstanceSource.paged.wants`) */
const PagedWantsMs = 200;
const EmptyInt = new Int32Array(0);
const EmptyUint = new Uint32Array(0);

/**
 * the pixels a template's coarse level may be off by where it is drawn, its spacing (a level coarser each halving: its
 * sample's spacing twice its level's before, each from its own distance), `PagedCullView.coarse`
 */
export const PagedCoarsePixels = 4;

/** A store's object's part of the cull it shares (`PagedShare`) */
interface SharePart extends StageRowsPart {
  /** its members' stages at most (its lists') */
  levelCount: number;
  /** its last dispatch asked for the raster's split */
  raster: boolean;
  front: Uint32Array | undefined;
  readonly dataVersion: () => number;
  /** advanced where a member's levels or padding may have changed (`Merged.memberChanges`), not by a page written */
  readonly levelsVersion: () => number;
  /** its records of the cull another part ran (`view`: the cull's, `PagedShare.view`) */
  readonly refresh: () => void;
  /** the cull (`PagedShare.generation`) whose second phase it asked for */
  secondDone: number;
  /** its records predicted again by the stage rows as they are now, for its last dispatch's view (none: none) */
  readonly predictAgain: () => void;
  /** when it last predicted its records (`performance.now()`): its stages let go only while it predicts */
  predictedAt: number;
}

/**
 * A page store object's stages' geometry made and freed by its host (`StageMaking`), by its source's `paged`. Why a
 * map: the hooks are a host's for the store's objects, set beside their sources; none (every host as yet), a stage is
 * made at once and never let go (nothing to free)
 */
const stageHooks = new WeakMap<object, Pick<StageRowsPart, 'make' | 'free'>>();
export function setPagedStageHooks(paged: object, hooks: Pick<StageRowsPart, 'make' | 'free'> | undefined) {
  if (hooks) stageHooks.set(paged, hooks);
  else stageHooks.delete(paged);
}

/**
 * The cull the objects of a page store share (`MergedInstanceSource.paged.shared`; an object of a store of one a
 * share of its own): one culler, the store's changes synced once, its regions of one shape (the most stages of a
 * member, the raster's and the ghost's where any asked), a member's stages its rows' (`getStoreStageRows`), the
 * poses' front a member's object's. A view is culled once: the first object's dispatch culls, the
 * others' find it culled and write their records; a cull that replaces one other objects wrote records of (a shape
 * or a split another asked for after) has them written again. Why: the poses (32 B a particle) and a cull a frame
 * were an object's each (particle-store.md §2)
 */
interface PagedShare {
  readonly culler: PagedCuller;
  readonly parts: SharePart[];
  /** the regions' shape: the stages a member (0 none), the raster's and the ghost's (kept once asked) */
  levels: number;
  /** per member and stage the distances its instances may be at it for the last cull (`StoreStageRows.ranges`) */
  stageRanges: Float32Array;
  /** a stage row has a band taken by each part's distance (`StageByShift`): its objects' draws with `dLevelBand` */
  levelBand: boolean;
  /** per member its stages' largest corrected reach (`StoreStageRows.reaches`): the records predicted by it */
  stageReaches: Float32Array;
  /** per member and stage the distances its instances are at it, made or not (`StoreStageRows.mapped`): its wants */
  mappedRanges: Float32Array;
  /** stage `j` of member `m` wanted (`StageMaking.want`): its instances may be at it, the nearest at `distance` */
  want: (m: number, j: number, distance: number) => void;
  /** the stage rows as last written: a stage's object (`getStageRowObject`) the one whose record draws it */
  rows: StoreStageRows | undefined;
  /** advanced where a stage's object changed: the objects' records laid out again */
  objectsVersion: number;
  raster: boolean;
  ghost: boolean;
  shapeVersion: number;
  /** advanced by a cull */
  generation: number;
  /** the last cull's view: its frustum, camera plane and transient transform */
  readonly view: Float64Array;
  /** the last cull has a second phase to run, by a part's asking (`secondDone`) */
  pending: boolean;
  sync: (source: PagedCullSource, changes: PagedCullChanges, reaches: ArrayLike<number>) => void;
  setShape: () => void;
  /** `range`: the words of `front` that changed alone (its layout the same), else all of it */
  setFront: (part: SharePart, front: Uint32Array, range?: readonly [number, number]) => void;
  setRaster: (part: SharePart, raster: boolean) => void;
  /**
   * the base of the copies' coarse levels (`getLodLevelsBase`, `PagedCullView.coarse`): one for the share, its sphere
   * members' pixel size's, whatever the object dispatching. Why one: the objects' dispatches cull one view
   */
  coarseBase: number;
  /** the members' stage rows for `lod` (`stageRanges` with them) */
  writeStageRows: (lod: LodView) => void;
  /** culls `view` (the part's: the share's shape and ranges where it is of several) unless it stands */
  cull: (
    part: SharePart,
    view: PagedCullView,
    pyramid: OcclusionPyramid | undefined,
    lod: LodView,
    shared: { readonly raster?: MergedRasterParams; readonly ghost: boolean } | undefined,
  ) => void;
  cullSecond: (pyramid: OcclusionPyramid | undefined) => boolean;
  detach: (part: SharePart) => void;
}

const shares = new WeakMap<object, PagedShare>();

const sameArrays = (a: Uint32Array, b: Uint32Array) => {
  if (a.length !== b.length) return false;
  for (let i = 0; i < a.length; ++i) if (a[i] !== b[i]) return false;
  return true;
};
const sameRows = (a: StoreStageRows, b: StoreStageRows) =>
  sameArrays(a.members, b.members) && sameArrays(a.stages, b.stages);
/** the same objects and classes a stage (`StageClassShift`): the records' layout the same */
const sameObjects = (a: StoreStageRows, b: StoreStageRows) => {
  if (a.stages.length !== b.stages.length || !sameArrays(a.members, b.members)) return false;
  const classBits = StageClassMask << StageClassShift;
  for (let o = 0; o < a.stages.length; o += PagedStageRowWords) {
    if (a.stages[o + StageObject] !== b.stages[o + StageObject]) return false;
    if ((a.stages[o + StageFlags] & classBits) !== (b.stages[o + StageFlags] & classBits)) return false;
  }
  return true;
};

function createPagedShare(
  compute: ComputeContext,
  resources: GraphicsResources,
  token: NonNullable<NonNullable<MergedInstanceSource['paged']>['shared']> | undefined,
): PagedShare {
  const culler = createPagedCuller(compute, resources);
  const parts: SharePart[] = [];
  /** the stages made by wants (`levels-of-detail.md` §1), the anchors always */
  const making = createStageMaking();
  let storeVersion = 0;
  /** advanced where the store's members changed (a member given, the pool grown): their reaches */
  let membersVersion = 0;
  let rowsVersion = 0;
  /** the stage rows as last written, and what they were of */
  let stageRows: StoreStageRows | undefined;
  let stageKey = '';
  /** the view's scales the rows were written by (`isSameRowScale`) */
  let stageDepthScale = NaN;
  let stagePixelSize = NaN;
  let lastGhost = false;
  let secondResult: boolean | undefined;
  let firstEnded = true;
  const key = new Float64Array(6 * 4 + 4 + 16 + 21).fill(NaN);
  const next = new Float64Array(key.length);
  /** the part member `m` is of */
  const ownerOf = (m: number) => {
    for (const p of parts) if (p.reaches[m] >= 0) return p;
    return undefined;
  };
  const memberCount = () => {
    let n = 0;
    for (const p of parts) n = Math.max(n, p.reaches.length);
    return n;
  };
  /** the front and the raster rows: a part's own, or of several a member's object's */
  function writeFront(range?: readonly [number, number]) {
    if (parts.length === 1) {
      if (parts[0].front) culler.setPosesFront(parts[0].front, range);
      return;
    }
    let size = 0;
    let header: Uint32Array | undefined;
    for (const p of parts) {
      if (p.front && p.front.length > size) {
        size = p.front.length;
        header = p.front;
      }
    }
    if (!header) return;
    const front = new Uint32Array(size);
    front.set(header.subarray(0, 4));
    const row = CulledSegmentVec4s * 4;
    for (let m = 0, n = (size - 4) / row; m < n; ++m) {
      const from = ownerOf(m)?.front;
      const o = 4 + m * row;
      if (from && from.length >= o + row) front.set(from.subarray(o, o + row), o);
    }
    culler.setPosesFront(front);
  }
  /** the share's coarse base: its first sphere member's levels' (of a pixel size, not ranges), the default without */
  function getShareCoarseBase() {
    for (const p of parts) {
      for (let m = 0; m < p.reaches.length; ++m) {
        if (!(p.reaches[m] >= 0)) continue;
        const l = p.levelsOf(m);
        if (l && l.length > 0 && !l.ranges && (l.pixelSize ?? 0) > 0) return getLodLevelsBase(l);
      }
    }
    return getLodLevelsBase(undefined);
  }
  /** whether any object frees its stages' geometry (`SharePart.free`), else a stage made stays */
  let freeing = false;
  /**
   * the members' stage rows (`getStoreStageRows`: a member's ranges by `lod`), made
   * again where a member's levels, its raster's split, the regions' shape or the view's scales changed; not where a
   * page was written (streaming)
   */
  function writeStageRows(lod: LodView) {
    freeing = parts.some((p) => !!p.free);
    let key = `${membersVersion},${parts.length},${share.levels}`;
    // a part's classes too (none while its copies have layers of their own): the rows' class bits
    for (const p of parts) key += `;${p.levelsVersion()},${p.raster ? 1 : 0},${p.classSizes?.join(' ') ?? ''}`;
    if (
      key === stageKey &&
      stageRows &&
      isSameRowScale(stageDepthScale, lod.depthScale) &&
      isSameRowScale(stagePixelSize, lod.pixelSize)
    ) {
      writeMade(stageRows);
      return;
    }
    stageKey = key;
    stageDepthScale = lod.depthScale;
    stagePixelSize = lod.pixelSize;
    madeVersion = making.version;
    share.coarseBase = getShareCoarseBase();
    PagedShareCounts.rows += 1;
    const rows = getStoreStageRows(parts, memberCount(), share.levels, lod, making.isMade);
    PagedShareCounts.classed = countClassedStages(rows.stages);
    const before = stageRows;
    stageRows = rows;
    share.stageRanges = rows.ranges;
    share.levelBand = hasStageBy(rows.stages);
    share.mappedRanges = rows.mapped;
    share.stageReaches = rows.reaches;
    share.rows = rows;
    if (!before || !sameObjects(before, rows)) share.objectsVersion += 1;
    if (before && sameRows(before, rows)) return;
    culler.setStageRows(rows);
    rowsVersion += 1;
  }
  /** the part that draws stage `j` of member `m` (its stage row's object) */
  const stagePart = (m: number, j: number) =>
    stageRows && m < stageRows.members.length / PagedMemberRowWords
      ? parts[getStageRowObject(stageRows, m, j)]
      : undefined;
  const makeStage = (m: number, j: number) => stagePart(m, j)?.make?.(m, j) ?? true;
  /**
   * stage `j` of member `m` let go (its geometry freed) where its object frees geometry and predicted its records
   * within the cooldown. Why: its wants are its object's predictions; an object not dispatched (another's view moving,
   * its own still) wants nothing, and its stages would go to their anchor
   */
  function letGoStage(m: number, j: number, time: number) {
    const p = stagePart(m, j);
    if (!p?.free || time - p.predictedAt > PagedStageTimes.letGoCooldownMs) return false;
    p.free(m, j);
    return true;
  }
  /** the stages made as the rows have them (`StageMaking.version`) */
  let madeVersion = -1;
  /** a stage made or let go: the rows' flags and ranges written again, not the rows made again */
  function writeMade(rows: StoreStageRows) {
    if (madeVersion === making.version) return;
    madeVersion = making.version;
    PagedShareCounts.made += 1;
    if (!setStageRowsMade(rows, making.isMade)) return;
    culler.setStageRows(rows);
    rowsVersion += 1;
  }
  const share: PagedShare = {
    culler,
    parts,
    levels: 0,
    coarseBase: getLodLevelsBase(undefined),
    stageRanges: new Float32Array(0),
    levelBand: false,
    stageReaches: new Float32Array(0),
    mappedRanges: new Float32Array(0),
    want(m, j, distance) {
      // the anchor always made: not wanted, not counted; nor one made where none is let go (its wants only keep it)
      if (!freeing && making.isMade(m, j)) return;
      if (stageRows && isStageAnchor(stageRows, m, j)) return;
      making.want(m, j, distance);
    },
    rows: undefined,
    objectsVersion: 0,
    raster: false,
    ghost: false,
    shapeVersion: 0,
    generation: 0,
    view: new Float64Array(6 * 4 + 4 + 16).fill(NaN),
    pending: false,
    sync(source, changes, reaches) {
      // the store's changes once, whichever of its objects syncs first
      const taken = token ? token.takeChanges() : changes;
      culler.sync(source, taken, token ? token.reaches : reaches);
      if (
        taken.written.length > 0 ||
        taken.released.length > 0 ||
        taken.runs.length > 0 ||
        taken.extras.length > 0 ||
        taken.grown ||
        (taken.members?.size ?? 0) > 0
      ) {
        storeVersion += 1;
        if (taken.grown || (taken.members?.size ?? 0) > 0) membersVersion += 1;
        // a member another object's now: the front's of its (its stage rows by `membersVersion`)
        if (parts.length > 1) writeFront();
      }
    },
    setShape() {
      let levels = 0;
      for (const p of parts) levels = Math.max(levels, p.levelCount);
      if (levels === share.levels) return;
      share.levels = levels;
      share.shapeVersion += 1;
    },
    setFront(part, front, range) {
      part.front = front;
      writeFront(range);
    },
    writeStageRows,
    setRaster(part, raster) {
      if (raster && !share.raster) {
        share.raster = true;
        share.shapeVersion += 1;
      }
      part.raster = raster;
    },
    cull(part, own, pyramid, lod, shared) {
      const several = parts.length > 1;
      PagedShareCounts.asked += 1;
      // the stages wanted by the records predicted made, those wanted no more let go (a view culled: a still one's
      // stages stand); a stage's object makes its geometry (`make`), drawn by its stand-in until then
      const rowsBefore = rowsVersion;
      const time = performance.now();
      making.update(time, makeStage, freeing ? (m, j) => letGoStage(m, j, time) : false);
      // a member's stages its rows' (its ranges by the view's scales)
      writeStageRows(lod);
      // other stages made: every object's records predicted again by them (a copy at a stage now made, or now let go,
      // in another region), this one's too
      if (rowsVersion !== rowsBefore) for (const p of parts) p.predictAgain();
      const coarse = own.coarse && { ...own.coarse, base: share.coarseBase };
      // the class regions: an object's each where any object draws by class (`StageClassShift`)
      const classObjects = parts.some((p) => (p.classSizes?.length ?? 0) > 0) ? parts.length : 0;
      // of several objects: the share's shape, the split and the ghost the view's
      const view: PagedCullView = several
        ? {
            ...own,
            coarse,
            levelCount: share.levels,
            rasterRegions: share.raster,
            raster: share.raster ? shared?.raster : undefined,
            ghost: shared ? shared.ghost && share.ghost : lastGhost,
            classObjects,
          }
        : { ...own, coarse, levelCount: share.levels, classObjects };
      const k = next;
      for (let i = 0; i < 6; ++i) {
        const { normal, constant } = view.frustum[i as 0];
        k[i * 4] = normal[0];
        k[i * 4 + 1] = normal[1];
        k[i * 4 + 2] = normal[2];
        k[i * 4 + 3] = constant;
      }
      k[24] = view.cameraPlane.normal[0];
      k[25] = view.cameraPlane.normal[1];
      k[26] = view.cameraPlane.normal[2];
      k[27] = view.cameraPlane.constant;
      if (view.objectTransform) k.set(view.objectTransform, 28);
      else k.fill(0, 28, 44);
      let v = storeVersion + rowsVersion + culler.frameVersion;
      for (const p of parts) v += p.dataVersion();
      k[44] = v;
      k[45] = pyramid ? 1 : 0;
      k[46] = (view.pyramidToCome ? 1 : 0) + (view.secondPhase ? 2 : 0) + (view.ghost ? 4 : 0);
      k[47] = view.raster?.radius ?? 0;
      k[48] = view.raster?.scale ?? 0;
      k[49] = view.raster?.near ?? 0;
      k[50] = view.raster?.ortho ? 1 : 0;
      k[51] = view.coarse?.scale ?? 0;
      k[52] = view.coarse?.pixels ?? 0;
      k[53] = view.coarse?.ortho ? 1 : 0;
      k[54] = view.maxInstances ?? 0;
      k[55] = view.levelCount + (view.rasterRegions ? 16 : 0);
      // a member's stages its rows' (`writeStageRows`, in `rowsVersion`), by the view's scales
      k[56] = lod.depthScale;
      k[57] = lod.pixelSize;
      // the object's distance range: one for the share, its objects all one representation's (its `lod`)
      const band = getBand(view.band);
      k[58] = band[0];
      k[59] = band[1];
      for (let i = 60; i < 64; ++i) k[i] = 0;
      k[64] = view.coarse?.base ?? 0;
      // of one object every dispatch that gets here culls (its own key decided); of several a view once
      let same = several;
      for (let i = 0; same && i < k.length; ++i) same = k[i] === key[i];
      if (same) return;
      key.set(k);
      // the last cull's second phase not run (another view first): its cursors read, its rooms grown
      if (share.pending && !firstEnded) {
        firstEnded = true;
        culler.endFirst();
      }
      PagedShareCounts.culled += 1;
      culler.cull(view, pyramid);
      share.generation += 1;
      share.view.set(k.subarray(0, 44));
      lastGhost = !!view.ghost;
      share.pending = culler.culled && !!pyramid;
      firstEnded = !share.pending;
      secondResult = undefined;
      // the others' records of this cull (theirs were of the one it replaced)
      for (const p of parts) if (p !== part) p.refresh();
    },
    cullSecond(pyramid) {
      if (secondResult !== undefined) return secondResult;
      secondResult = !!pyramid && culler.cullSecond(pyramid);
      if (!secondResult && !firstEnded) culler.endFirst();
      firstEnded = true;
      // `pending` stands until the next cull: every object of the store writes its records of this second phase
      // (`isSecondPending`, once each by `secondDone`)
      return secondResult;
    },
    detach(part) {
      const i = parts.indexOf(part);
      if (i >= 0) parts.splice(i, 1);
      if (parts.length > 0) {
        share.setShape();
        return;
      }
      if (token) shares.delete(token);
      culler.destroy();
    },
  };
  return share;
}

/**
 * the view's pixels a unit for a copy's coarse level (`LodView`: perspective by depth, orthographic everywhere), its
 * base the object's levels' pixel size's (`getLodLevelsBase`)
 */
function getCoarse(lod: LodView, levels: LodLevelsValue | undefined) {
  const base = getLodLevelsBase(levels);
  if (lod.depthScale > 0) return { scale: 1 / lod.depthScale, ortho: false, pixels: PagedCoarsePixels, base };
  if (lod.pixelSize > 0) return { scale: 1 / lod.pixelSize, ortho: true, pixels: PagedCoarsePixels, base };
  return undefined;
}

const dispatchItems = (kernel: ComputeKernel, n: number) => {
  kernel.dispatch(Math.max(1, Math.ceil(n / 64)));
};

export function createPagedMergedCuller(
  compute: ComputeContext,
  resources: GraphicsResources,
  merged: Merged,
  members: readonly MergeRecord[],
  indexed: boolean,
  items?: ItemIndexPattern,
  /** items with levels by patterns (`createMergedCuller`'s): a record's indices those of the pattern it is drawn by */
  itemLevels?: { readonly patterns: readonly ItemIndexPattern[]; readonly level: ValueCell<number> },
): MergedCuller {
  return UserTiming.span('renderable: culler', () =>
    makePagedMergedCuller(compute, resources, merged, members, indexed, items, itemLevels),
  );
}

function makePagedMergedCuller(
  compute: ComputeContext,
  resources: GraphicsResources,
  merged: Merged,
  members: readonly MergeRecord[],
  indexed: boolean,
  items?: ItemIndexPattern,
  itemLevels?: { readonly patterns: readonly ItemIndexPattern[]; readonly level: ValueCell<number> },
): MergedCuller {
  const { values, segments, source } = merged;
  const getItemLevel = () =>
    itemLevels ? Math.max(0, Math.min(itemLevels.patterns.length - 1, Math.round(itemLevels.level.ref.value))) : 0;
  /** the pattern the records were laid out by (`ItemLevelsSchema.itemLevel`): another lays them out again */
  let seenItemLevel = -1;
  /** member `i`'s levels as the object's buffers hold them (`Merged.lodLevels`): its own are ahead while it updates */
  const levelsOf = (i: number) =>
    (merged.lodLevels[i] ?? members[i].lodLevels)?.ref.value as LodLevelsValue | undefined;
  const paged = source!.paged!;
  // the cull: a store's objects' one (`PagedShare`), else its own
  const token = paged.shared;
  let share = token ? shares.get(token) : undefined;
  if (!share) {
    share = createPagedShare(compute, resources, token);
    if (token) shares.set(token, share);
  }
  const shared = share;
  const culler = shared.culler;
  const part: SharePart = {
    reaches: paged.reaches,
    levelCount: 0,
    raster: false,
    front: undefined,
    dataVersion: () => dataVersion,
    // the members' changes as the object's sync counted them (a member's levels among them), and their count
    levelsVersion: () => segmentCount + merged.memberChangeCount,
    levelsOf: (m) => (m < segmentCount ? levelsOf(m) : undefined),
    largestOf: (m) => (members[m] as MergeRecord & { padding?: ValueCell<number> }).padding?.ref.value ?? 0,
    refresh: () => refresh(),
    secondDone: -1,
    predictAgain: () => predictAgain(),
    predictedAt: Number.NEGATIVE_INFINITY,
    make: (m, j) => stageHooks.get(paged)?.make?.(m, j) ?? true,
    get free() {
      return stageHooks.get(paged)?.free;
    },
    get classSizes() {
      return getClassSizes();
    },
    classCountOf: (m, j, count) => (hasItemClasses ? getStageItems(m, j, count) : count),
  };
  shared.parts.push(part);
  const stride = indexed ? IndirectRecordBytes.indexed : IndirectRecordBytes.vertex;
  /** surfaces in the vertex arena: a member's count the one read back (`Merged.drawnCounts`), not its draw count */
  const arenaDrawn = 'drawIndirect' in merged.values;
  const words = stride / 4;
  // a storage buffer's size a multiple of 4: of 16 (a vec4's) where that is within the device's binding limit, else of
  // 4 (the limit 2^31 - 4: rounded up to 16, 2^31, refused); a growth's 1.5 times capped at the limit by its caller
  const createBuffer = (bytes: number, label: string) => {
    const aligned = Math.ceil(bytes / 16) * 16;
    const size = aligned <= compute.maxStorageBufferSize ? aligned : Math.ceil(bytes / 4) * 4;
    return compute.createBuffer(Math.max(16, size), label);
  };

  const args = ValueCell.create(createBuffer(16, 'paged draw records'));
  /** the second phase's records (`dispatchSecond`): its own regions, drawn after the first's */
  let secondArgs = createBuffer(16, 'paged draw records, second phase');
  /** the share's cull its records are of (`PagedShare.generation`), its shape they are laid out by */
  let seenGeneration = -1;
  let seenShape = -1;
  const isSecondPending = () =>
    shared.pending && part.secondDone !== shared.generation && seenGeneration === shared.generation;
  /** its lists another view's than its last dispatch's (`MergedCuller.viewLost`) */
  let viewLost = false;
  /** it asked for the raster's split (kept): its lists the raster's too */
  let ownRaster = false;
  let secondDispatched = false;
  /** the poses, a page store's `CulledData` (its segments in front), and the regions' store indices */
  const poses = ValueCell.create(culler.poses);
  const indices = ValueCell.create(culler.indices);
  /** its copies' markers (`MergedInstanceSource.paged.copyMarkers`) as last uploaded */
  const copyMarkers = ValueCell.create(createBuffer(16, 'paged copy markers'));
  let copyMarkersVersion = -1;
  /** its copies' own layers (`MergedInstanceSource.paged.copyLayers`) as last uploaded */
  const copyLayers = ValueCell.create(createBuffer(16, 'paged copy layers'));
  let copyLayersVersion = -1;
  /**
   * small surfaces drawn by class (`IsoClasses`, `particle-store.md` §2), as off the store: surfaces in the vertex arena
   * drawn indexed by its triangles. Not while its copies have layers of their own (`dCopyLayers`, as synced): a store's
   * surface binds five storage buffers, a data page, its copies' markers, then the triangles: the core limits' 8, the
   * layers' one more
   */
  const isoIndices = (values as { isoIndices?: ValueCell<StorageBuffer> }).isoIndices;
  const hasClasses = MergedCullerLimits.isoClasses && indexed && arenaDrawn && !!isoIndices && !items;
  /**
   * items drawn by class too, quads (spheres, points) and tubes (their points): a class's items one indexed draw by the
   * shared indices (a level's pattern's) from item 0, a copy's member's items from its first (`segmentClassItems`),
   * those past its count not drawn; its classes up to its largest member's items, so none a draw of its own
   */
  const isTubes = !!items && !!itemLevels && items.name.startsWith('tube');
  const hasItemClasses =
    MergedCullerLimits.isoClasses && indexed && !!items && ((!itemLevels && items.name === 'quad') || isTubes);
  /** the largest member's items (`drawCountMax` by its counted pattern) */
  const getMostItems = () => (items ? (merged.values.drawCountMax.ref.value as number) / items.pattern.length : 0);
  /** the pattern of level `j`'s draws of items of `itemCount`: a tube's level's, else the items' own */
  const getLevelPattern = (j: number, itemCount: number) =>
    itemLevels
      ? itemLevels.patterns[
          getItemListPattern(resources.limits, itemLevels.patterns, getItemLevel(), levelCount > 0, j, itemCount)
        ]
      : items!;
  /**
   * the items stage `j` of member `m` draws (of `count` indices): a sphere level's its strided count's, a tube's its
   * points (one where its level's pattern is of its first alone, the octahedron)
   */
  const getStageItems = (m: number, j: number, count: number) => {
    if (!isTubes) return count / items!.pattern.length;
    const points = (members[m]?.drawCount.ref.value as number | undefined) ?? 0;
    return Math.min(points / items!.pattern.length, getLevelPattern(j, getMostItems()).geometryItems ?? Infinity);
  };
  /** the most triangles of a class its stages are drawn by (`getClassSizes`): 0 none */
  const getClassTriangles = () =>
    hasClasses && !culledValues.dCopyLayers.ref.value
      ? getIsoClassTriangles(objectLevels()?.classTriangles, segmentCount)
      : 0;
  let classSizesKey = -1;
  /** the class sizes the records were laid out by (`layoutRecords`) */
  let seenClassSizes: readonly number[] | undefined;
  let classSizes: readonly number[] = [];
  /**
   * its classes' draw counts (`StageRowsPart.classSizes`): a surface's triangles' vertices (`IsoClasses` up to its
   * limit), items' indices (`getItemClassSizes`, up to its largest member's, of `AutoItemClass` members on); empty: none
   */
  function getClassSizes(): readonly number[] {
    if (hasItemClasses) {
      const most = segmentCount >= AutoItemClass.members ? getMostItems() : 0;
      if (most !== classSizesKey) {
        classSizesKey = most;
        classSizes = most > 0 ? getItemClassSizes(most, 1) : [];
      }
      return classSizes;
    }
    const most = getClassTriangles();
    if (most !== classSizesKey) {
      classSizesKey = most;
      classSizes = most > 0 ? IsoClasses.filter((t) => t <= most).map((t) => t * 3) : [];
    }
    return classSizes;
  }
  /**
   * the class records' words (`drawIndirect`: vertex count, instance count, first vertex, first instance; items
   * `drawIndexedIndirect`: index count, instance count, first index, base vertex, first instance)
   */
  const classWords = hasItemClasses ? 5 : 4;
  /** its class records (and lists): a level's `StoreClasses` where it draws by class (`getClassSizes`) */
  const classRecordCount = () => (getClassSizes().length > 0 ? levelBlocks() * StoreClasses : 0);
  const culledValues: CulledValues = {
    sCulledIndices: indices,
    sCulledData: poses,
    dCulled: ValueCell.create(true),
    dCulledPaged: ValueCell.create(true),
    dLevelBand: ValueCell.create(false),
    sCopyMarkers: copyMarkers,
    dCopyMarkers: ValueCell.create(false),
    sCopyLayers: copyLayers,
    dCopyLayers: ValueCell.create(false),
    // read where it draws by class (`getClassSizes`), as its stage rows were written
    dIsoClasses: ValueCell.create(false),
    dItemClasses: ValueCell.create(false),
    sIsoClassTriangles: hasClasses ? isoIndices! : poses,
    uIsoClass: ValueCell.create(0),
  };
  /** the class draws' define: a surface's (its triangles bound) or items' (none bound more) */
  function syncClassDefines() {
    const on = getClassSizes().length > 0;
    ValueCell.updateIfChanged(culledValues.dIsoClasses, on && !hasItemClasses);
    ValueCell.updateIfChanged(culledValues.dItemClasses, on && hasItemClasses);
  }
  /** its copies' own layers uploaded whole where they changed (a state's), the buffer grown to half again */
  function syncCopyLayers() {
    const l = paged.copyLayers;
    if (!l || l.version === copyLayersVersion) return;
    copyLayersVersion = l.version;
    ValueCell.updateIfChanged(culledValues.dCopyLayers, l.buffer.length > 0);
    if (l.buffer.length === 0) return;
    if (copyLayers.ref.value.byteLength < l.buffer.byteLength) {
      copyLayers.ref.value.destroy();
      ValueCell.update(copyLayers, createBuffer(Math.ceil(l.buffer.byteLength * 1.5), 'paged copy layers'));
    }
    copyLayers.ref.value.write(l.buffer);
  }
  /**
   * the copies' markers uploaded where they changed (a mark between frames: before the frame's draws, its cull), the
   * buffer grown to half again; read where the source has copies
   */
  function syncCopyMarkers() {
    const m = paged.copyMarkers;
    if (!m || m.version === copyMarkersVersion) return;
    const first = copyMarkersVersion < 0;
    copyMarkersVersion = m.version;
    // the blocks' bytes changed (all where the buffer is new, the first sync's)
    let ranges = m.takeChanged();
    ValueCell.updateIfChanged(culledValues.dCopyMarkers, m.words.length > 0);
    if (m.words.length === 0) return;
    if (copyMarkers.ref.value.byteLength < m.byteLength) {
      copyMarkers.ref.value.destroy();
      ValueCell.update(copyMarkers, createBuffer(Math.ceil(m.byteLength * 1.5), 'paged copy markers'));
      ranges = undefined;
    }
    if (first) ranges = undefined;
    const buffer = copyMarkers.ref.value;
    buffer.write(m.words);
    // whole words (the blocks' bytes a multiple of four)
    const blocks = Math.min(Math.ceil((m.byteLength - m.words.byteLength) / 4) * 4, m.bytes.length);
    if (blocks === 0) return;
    if (!ranges) {
      buffer.write(new Uint8Array(m.bytes.buffer, 0, blocks), m.words.byteLength);
      return;
    }
    for (let k = 0; k < ranges.length; k += 2) {
      const start = Math.floor(ranges[k] / 4) * 4;
      const end = Math.min(Math.ceil(ranges[k + 1] / 4) * 4, blocks);
      if (end > start) buffer.write(new Uint8Array(m.bytes.buffer, start, end - start), m.words.byteLength + start);
    }
  }
  const argsValues = {
    uRecordCount: ValueCell.create(0),
    uRecordWords: ValueCell.create(words),
    uSegmentCount: ValueCell.create(0),
    uLevels: ValueCell.create(1),
    uMemberCount: ValueCell.create(0),
    uSecond: ValueCell.create(0),
    uIndexRoom: ValueCell.create(0),
    uRasterLevels: ValueCell.create(0),
    uFirstsBase: ValueCell.create(0),
    uRoomsBase: ValueCell.create(0),
    uClassRecords: ValueCell.create(0),
    uClassRegion: ValueCell.create(0),
    uClassWords: ValueCell.create(0),
    uClassStride: ValueCell.create(4),
    counts: ValueCell.create(culler.counts),
    bases: ValueCell.create(culler.bases),
    prior: ValueCell.create(culler.secondCounts),
    args,
  };
  let argsKernel: ComputeKernel | undefined;
  let preparing = false;
  const kernelsReady = () => {
    if (compute.hasKernels(PagedCullKernels)) return true;
    if (!preparing) {
      preparing = true;
      compute.prepareKernels(PagedCullKernels).finally(() => (preparing = false));
    }
    return false;
  };

  let dataVersion = 0;
  /** the culler's frame version (`PagedCuller.frameVersion`) as the last dispatch saw it */
  let seenFrameVersion = 0;
  let dispatchVersion = 0;
  let levelCount = 0;
  let segmentCount = 0;
  /** the records' words as written; per segment its member's changes and its offset as read (`layoutRecords`) */
  let writtenRecords = new Uint32Array(0);
  /**
   * a member's draw count a level block (`levelBlocks`), before a class draw takes it (its record's then 0): what the
   * sphere raster's chunks are sized by (`setChunkCapacity`), a stage's copies drawn either way
   */
  let levelDraws = new Uint32Array(0);
  /**
   * the records' template written (`layoutRecords`), and as the second phase's buffer last had it: written there only
   * where it changed (the kernel writes a record's instance count and first alone), not a phase (a frame while moving)
   */
  let templateVersion = 0;
  let secondTemplate = -1;
  /** the members whose records changed since the second phase's buffer was last written (all: -1 to `segmentCount`) */
  let secondLo = 0;
  let secondHi = -1;
  let secondAll = true;
  let seenChanges = new Uint32Array(0);
  let seenOffsets = new Float64Array(0);
  let seenBlocks = -1;
  /** the share's stage objects the records were laid out by (`PagedShare.objectsVersion`) */
  let seenObjects = -1;
  /** the view of the last dispatch and the data's version: a still view culls nothing again (its records stand) */
  // the frustum, the camera plane, the level ranges, the rest, the raster's split, the transient transform, the view's
  // pixels a unit, the budget, the object's distance range
  const dispatchedKey = new Float64Array(6 * 4 + 4 + 16 + 4 + 3 + 16 + 2 + 1 + 2).fill(NaN);
  const dispatchKey = new Float64Array(dispatchedKey.length);
  let segmentDataVersion = -1;
  let frontSegments = -1;

  /**
   * whether the records have the raster's blocks (from the first dispatch with its split) and the ghost's (from the
   * first with the ghost on), kept after
   */
  let rasterRegion = false;
  let rasterDispatched = false;
  let ghostRegion = false;
  let ghostDispatched = false;
  /** the blocks of records (a segment's each): the levels', the raster's, the ghost's */
  const levelBlocks = () => Math.max(1, shared.levels);
  const ghostBlock = () => levelBlocks() * (rasterRegion ? 2 : 1);
  const recordBlocks = () => ghostBlock() + (ghostRegion ? 2 : 0);
  /**
   * the ghost's level (`getGhostLevel`): of the object's own levels, the store's other objects may have more
   * (`levelBlocks`)
   */
  const ghostLevel = (far: boolean) => {
    const levels = itemLevels && levelCount > 0 ? Math.min(levelBlocks(), levelCount) : levelBlocks();
    return far ? levels - 1 : getGhostLevel(itemLevels?.patterns, levels);
  };
  /**
   * the level of block `k` of a member of `levels` (a raster block its level's, the ghost's two its ghost's levels,
   * `getGhostLevels`, of items their lists')
   */
  const blockLevel = (k: number, levels: LodLevelsValue | undefined) => {
    const blocks = levelBlocks();
    if (k < blocks) return k;
    if (k < ghostBlock()) return k - blocks;
    const far = k > ghostBlock();
    if (itemLevels || !levels?.length) return ghostLevel(far);
    const ghost = getGhostLevels(levels);
    return far ? ghost.far : ghost.near;
  };

  /** the object's levels: its member's of the most stages (`Merged.levelsMember`), its lists' */
  const objectLevels = () => levelsOf(merged.levelsMember());
  /** the object's distance range (`PagedCullView.band`): its `uLod`'s min and max, none without */
  const getObjectBand = (): readonly [number, number] | undefined => {
    const lod = (values as { uLod?: ValueCell<Vec4> }).uLod?.ref.value;
    return lod ? [lod[0], lod[1]] : undefined;
  };
  function getLevelCount() {
    const lodLevels = objectLevels();
    return lodLevels ? Math.min(lodLevels.length, MaxCullLevels) : 0;
  }

  /**
   * The draw records' words but the instance count and first instance (the kernel's): a level's draw count (a
   * member's levels' counts, its draws without), its first index or vertex; written where they changed
   */
  function layoutRecords() {
    const blocks = recordBlocks();
    // the class records after the members' (`classLists`)
    const size = blocks * segmentCount * words + classRecordCount() * classWords;
    const itemLevel = getItemLevel();
    const memberItems = items ? merged.values.drawCountMax.ref.value / items.pattern.length : 0;
    const sizes = getClassSizes();
    const all =
      size !== writtenRecords.length ||
      seenBlocks !== blocks * 16 + levelCount ||
      seenItemLevel !== itemLevel ||
      seenObjects !== shared.objectsVersion ||
      seenClassSizes !== sizes;
    seenItemLevel = itemLevel;
    seenObjects = shared.objectsVersion;
    seenClassSizes = sizes;
    // a member's stage another object's (`getStageRowObject`): its record here draws nothing, the copies picked there
    // drawn by that object's (one pick a copy, one record: `particle-store.md` §2)
    const rows = shared.rows;
    const self = shared.parts.indexOf(part);
    const records = all ? new Uint32Array(size) : writtenRecords;
    if (all || levelDraws.length !== levelBlocks() * segmentCount) {
      const kept = levelDraws;
      levelDraws = new Uint32Array(levelBlocks() * segmentCount);
      if (!all) levelDraws.set(kept.subarray(0, Math.min(kept.length, levelDraws.length)));
    }
    const changes = merged.memberChanges;
    let changed = all;
    // the changed members' span: a block's records of it written, not all (a step changes a few members of thousands)
    let lo = segmentCount;
    let hi = -1;
    for (let s = 0; s < segmentCount; ++s) {
      // a member's row read again where its cells changed (`Merged.memberChanges`) or its offsets moved: thousands of
      // members an update, a values object's reads scattered and slow
      const offset = indexed ? segments.elementOffsets[s] : segments.drawBases[s];
      if (!all && seenChanges[s] === changes[s] && seenOffsets[s] === offset) continue;
      seenChanges[s] = changes[s];
      seenOffsets[s] = offset;
      changed = true;
      if (s < lo) lo = s;
      hi = s;
      const member = members[s];
      const memberLevels = levelCount > 0 ? levelsOf(s) : undefined;
      // a surface in the vertex arena: the count read back of its extraction (`Merged.drawnCounts`)
      const draws = arenaDrawn ? (merged.drawnCounts[s].ref.value as number) : (member.drawCount.ref.value as number);
      for (let k = 0; k < blocks; ++k) {
        const o = (k * segmentCount + s) * words;
        const j = blockLevel(k, memberLevels);
        const level = memberLevels?.[j];
        // none at a level past its own (the store's other objects may have more, `levelBlocks`): not its whole count, by
        // which the raster kept room for each copy at its finest
        records[o] = memberLevels?.length ? (level?.[2] ?? 0) : draws;
        // the level's range of the member's indices or vertices (a mesh's levels), from its first
        const levelFirst = level?.[5] ?? 0;
        if (indexed && items && itemLevels) {
          // the pattern of the level's list, or the one drawn; the items the member's, from its first vertex
          const drawn = getItemListPattern(
            resources.limits,
            itemLevels.patterns,
            itemLevel,
            levelCount > 0,
            j,
            memberItems,
          );
          records[o] = getPatternDrawCount(itemLevels.patterns[drawn], draws / items.pattern.length);
          records[o + 3] = (segments.elementOffsets[s] / 4 / items.pattern.length) * items.verticesPerItem;
        } else if (indexed && items) {
          records[o + 3] =
            ((segments.elementOffsets[s] / 4 + levelFirst) / items.pattern.length) * items.verticesPerItem;
        } else if (indexed) {
          records[o + 2] = segments.elementOffsets[s] / 4 + levelFirst;
        } else {
          records[o + 2] = segments.drawBases[s] + levelFirst;
        }
        if (k < levelBlocks()) levelDraws[k * segmentCount + s] = records[o];
        // drawn by its object's class draw (a level's block): its copies there, its own record draws none
        if (
          rows &&
          s < rows.members.length / PagedMemberRowWords &&
          (getStageRowObject(rows, s, j) !== self || (k < levelBlocks() && getStageRowClass(rows, s, j) >= 0))
        )
          records[o] = 0;
      }
    }
    if (all) {
      // a class's draws its triangles' vertices (a surface's past its own degenerate), items' its level's pattern's
      // indices of its items, its instances the kernel's
      const o = blocks * segmentCount * words;
      for (let k = 0, n = classRecordCount(); k < n; ++k) {
        const size = sizes[k % StoreClasses] ?? 0;
        records[o + k * classWords] = hasItemClasses
          ? getPatternDrawCount(getLevelPattern(Math.floor(k / StoreClasses), memberItems), size)
          : size;
      }
    }
    if (!changed) return false;
    seenBlocks = blocks * 16 + levelCount;
    let grown = false;
    if (args.ref.value.byteLength < records.byteLength) {
      args.ref.value.destroy();
      ValueCell.update(args, createBuffer(records.byteLength, 'paged draw records'));
      grown = true;
    }
    if (all || grown) args.ref.value.write(records);
    else writeSpan(args.ref.value, records, blocks, lo, hi);
    // the members whose records changed, for the chunk capacity: all, or a span (`setChunkCapacity`)
    laidOut = all ? undefined : [lo, hi];
    writtenRecords = records;
    templateVersion += 1;
    if (all) secondAll = true;
    else if (!secondAll) {
      secondLo = Math.min(secondLo, lo);
      secondHi = Math.max(secondHi, hi);
    }
    return true;
  }

  /** `records`' members `lo` to `hi` of each of its `blocks` (level-major: a block's members together) written */
  function writeSpan(
    buffer: { write(data: Uint32Array, offset: number): void },
    records: Uint32Array,
    blocks: number,
    lo: number,
    hi: number,
  ) {
    if (hi < lo) return;
    for (let k = 0; k < blocks; ++k) {
      const from = (k * segmentCount + lo) * words;
      const to = (k * segmentCount + hi + 1) * words;
      buffer.write(records.subarray(from, to), from * 4);
    }
  }

  /**
   * The poses' front (`CulledData` of a page store): its header (no instance arrays, the slots' first after the
   * segments, `CulledPagedFlag`) and the segments' data
   */
  function writePosesFront() {
    const tSegment = (values as { tSegment?: ValueCell<DataArray<Float32Array>> }).tSegment;
    const version = tSegment?.ref.version ?? -1;
    if (version === segmentDataVersion && frontSegments === segmentCount) return false;
    segmentDataVersion = version;
    const row = CulledSegmentVec4s * 4;
    // the same members: the rows that changed written alone (a level's start of one target), uploaded alone
    if (front && frontViews && frontSegments === segmentCount) {
      let lo = segmentCount;
      let hi = -1;
      for (let s = 0; s < segmentCount; ++s) {
        if (!writeCulledSegmentRow(frontViews, 4 + s * row, segments, s, tSegment?.ref.value)) continue;
        if (s < lo) lo = s;
        hi = s;
      }
      if (hi < 0) return false;
      shared.setFront(part, front, [4 + lo * row, 4 + (hi + 1) * row]);
      ValueCell.updateIfChanged(poses, culler.poses);
      return true;
    }
    frontSegments = segmentCount;
    const data = getCulledSegmentData(segments, tSegment?.ref.value);
    front = new Uint32Array(4 + segmentCount * row);
    front.set([0, segmentCount, 1 + segmentCount * CulledSegmentVec4s, CulledPagedFlag]);
    front.set(new Uint32Array(data.buffer, data.byteOffset, Math.min(data.length, front.length - 4)), 4);
    frontViews = getCulledSegmentViews(front);
    shared.setFront(part, front);
    ValueCell.updateIfChanged(poses, culler.poses);
    return true;
  }
  /** the poses' front as last written (`writePosesFront`): its rows written again where they changed */
  let front: Uint32Array | undefined;
  let frontViews: CulledSegmentViews | undefined;

  /**
   * per member its raster row (`rasterized`): its largest sphere (`padding`) at each level's scale, read again where
   * the member changed (`Merged.memberChanges`: thousands of members, a values object's reads slow, 2.7 ms the yeast's
   * all), written where a row changed
   */
  let rasterRows = new Float32Array(0);
  let rowChanges = new Uint32Array(0);
  function writeRasterRows() {
    const changes = merged.memberChanges;
    const all = rasterRows.length !== Math.max(1, segmentCount) * 4 || changes.length < segmentCount;
    const rows = all ? new Float32Array(Math.max(1, segmentCount) * 4) : rasterRows;
    if (all) rowChanges = new Uint32Array(segmentCount);
    let changed = all;
    for (let s = 0; s < segmentCount; ++s) {
      if (!all && rowChanges[s] === changes[s]) continue;
      rowChanges[s] = changes[s];
      const member = members[s] as MergeRecord & { padding?: ValueCell<number> };
      const padding = member.padding?.ref.value ?? 0;
      const memberLevels = member.lodLevels?.ref.value as LodLevelsValue | undefined;
      for (let j = 0; j < 4; ++j) {
        const r = padding * (memberLevels?.[j]?.[3] ?? 1);
        if (rows[s * 4 + j] !== r) changed = true;
        rows[s * 4 + j] = r;
      }
    }
    if (!changed) return false;
    rasterRows = rows;
    return true;
  }

  /** chunks of 64 spheres of all raster regions full (each member's instances at each level, `MergedRasterInput`) */
  let chunkCapacity = 0;
  /** the last `layoutRecords`' members whose records it wrote: a span, or all (undefined) */
  let laidOut: [number, number] | undefined;
  /** per member its chunks (`setChunkCapacity`): the capacity kept by the members that changed */
  let memberChunks = new Float64Array(0);
  /**
   * the instances by the chunks one takes at the least (`MergedRasterInput.leastChunks`), and per member those chunks
   * and its instances
   */
  const leastInstances = new Map<number, number>();
  let memberLeast = new Float64Array(0);
  let memberInstances = new Float64Array(0);
  /**
   * the raster's chunks at most (per member and level its instances times its chunks); `changed`: the members whose
   * counts changed alone (a step's: a few of thousands), else all (the records laid out again, other members)
   */
  function setChunkCapacity(changed?: Iterable<number>) {
    const n = Math.min(segmentCount, paged.source.pool.count);
    // none of another object's of the store (`paged.reaches` below 0): not culled into this one's regions
    const countOf = (s: number) => (paged.reaches[s] < 0 ? 0 : paged.source.pool.counts[s]);
    const levels = levelBlocks();
    const chunksOf = (s: number) => {
      let c = 0;
      for (let j = 0; j < levels; ++j) c += Math.ceil(levelDraws[j * segmentCount + s] / 6 / 64) * countOf(s);
      return c;
    };
    const setLeast = (s: number) => {
      if (memberInstances[s] > 0) {
        const left = leastInstances.get(memberLeast[s])! - memberInstances[s];
        if (left > 0) leastInstances.set(memberLeast[s], left);
        else leastInstances.delete(memberLeast[s]);
      }
      const least = (memberLeast[s] = getLeastChunks(levelDraws, 1, s, segmentCount, levels));
      const count = (memberInstances[s] = countOf(s));
      if (count > 0) leastInstances.set(least, (leastInstances.get(least) ?? 0) + count);
    };
    if (!changed || memberChunks.length !== n) {
      memberChunks = new Float64Array(n);
      memberLeast = new Float64Array(n);
      memberInstances = new Float64Array(n);
      leastInstances.clear();
      chunkCapacity = 0;
      for (let s = 0; s < n; ++s) {
        chunkCapacity += memberChunks[s] = chunksOf(s);
        setLeast(s);
      }
      return;
    }
    for (const s of changed) {
      if (s < 0 || s >= n) continue;
      const c = chunksOf(s);
      chunkCapacity += c - memberChunks[s];
      memberChunks[s] = c;
      setLeast(s);
    }
  }

  /**
   * per member its sphere (center, radius: four a member): the box of the pages its runs are in, padded by its reach;
   * none (radius -1) without instances. What a dispatch predicts its records by: a draw a level and member costs
   * whether it draws or not, thousands of members, most out of view. Kept by what changed: per page its members (as
   * last read), per member its box and its pages' count; a page written grows its members' boxes, a page let go leaves
   * them as they are (larger than they need be: a draw more predicted, never one less) until many are, then all boxes
   * again from the pages' (a pass over the pages' members). Not a pass over every page (of a page of a member a
   * particle, its particles) each sync: 1.4 s of a Chrome load
   */
  let memberSpheres = new Float64Array(0);
  let memberBoxes = new Float64Array(0);
  let memberPageCounts = new Int32Array(0);
  let pageMembers: (Int32Array | undefined)[] = [];
  let spheresSource: unknown;
  /** members whose box is larger than their pages' since the last pass over all */
  let staleBoxes = 0;
  /** the pages' members, a pair each: what a pass over all costs */
  let pagePairs = 0;
  /**
   * per member the read of a page that last listed it (`stampCount`): a page's members once each without a set a page
   * (the yeast drawn whole: tens of thousands of pages at once)
   */
  let memberStamps = new Int32Array(0);
  let stampCount = 0;
  let pageList = new Int32Array(0);
  /** the members of page `p` as its record and runs (or extras) say, once each; none for a free page */
  function getPageMembers(p: number): Int32Array | undefined {
    const src = paged.source;
    const r = src.records;
    const o = p * PagedRecordWords;
    const count = r[o + 6];
    if (count === 0) return undefined;
    if (memberStamps.length < src.pool.count) {
      const stamps = new Int32Array(Math.max(src.pool.count, memberStamps.length * 2));
      stamps.set(memberStamps);
      memberStamps = stamps;
    }
    if (stampCount === 0x7fffffff) {
      memberStamps.fill(0);
      stampCount = 0;
    }
    const stamps = memberStamps;
    const stamp = ++stampCount;
    let n = 0;
    const add = (m: number) => {
      if (m >= 0 && m < stamps.length) {
        if (stamps[m] === stamp) return;
        stamps[m] = stamp;
      }
      if (n === pageList.length) {
        const grown = new Int32Array(Math.max(64, n * 2));
        grown.set(pageList);
        pageList = grown;
      }
      pageList[n++] = m;
    };
    if (r[o + 5] === PagedPerParticleMembers) {
      const e = r[o + 11];
      const extras = src.extras;
      let last = -1;
      for (let j = 0; j < count; ++j) {
        const m = extras[(e + j) * 2];
        if (m !== last) add(m);
        last = m;
      }
    } else {
      // inline, not `add` a run: a tile-ordered template's 2.3 M runs
      const runs = src.runs;
      const k0 = r[o + 4];
      const kn = r[o + 5];
      if (pageList.length < n + kn) {
        const grown = new Int32Array(Math.max(64, (n + kn) * 2));
        grown.set(pageList.subarray(0, n));
        pageList = grown;
      }
      for (let k = 0; k < kn; ++k) {
        const m = runs[(k0 + k) * 4 + 2];
        if (m >= 0 && m < stamps.length) {
          if (stamps[m] === stamp) continue;
          stamps[m] = stamp;
        }
        pageList[n++] = m;
      }
    }
    return pageList.slice(0, n);
  }
  /** the records as floats (a page's box), made again where the records are another array */
  let recordFloats: Float32Array = new Float32Array(0);
  function getRecordFloats() {
    const r = paged.source.records;
    if (
      recordFloats.buffer !== r.buffer ||
      recordFloats.byteOffset !== r.byteOffset ||
      recordFloats.length !== r.length
    ) {
      recordFloats = new Float32Array(r.buffer, r.byteOffset, r.length);
    }
    return recordFloats;
  }
  /**
   * per template page (a nested list's) the box its copies place it in: its template's pages' box (in the template's
   * frame, as its records hold it) placed by each copy, their union. Why: a member's sphere of a template's page's box
   * is where no copy need be, a near copy's records not predicted (its spheres through the near plane, not the
   * raster's, not drawn at all)
   */
  let placedBoxes = new Map<number, Float64Array>();
  /** the template pages `placedBoxes` was made of */
  let placedPages = new Set<number>();
  /**
   * a placed box's id (never one again), and per member the id of the placed box its box was last grown by (-1 none,
   * reset with its box): a template's pages share one box, a member of many of them grown by it once, not once a page
   */
  const placedIds = new Map<Float64Array, number>();
  let placedIdCount = 0;
  let memberPlaced = new Int32Array(0);
  function setPlacedBoxes() {
    placedBoxes = new Map();
    placedPages = new Set();
    placedIds.clear();
    const src = paged.source;
    const r = src.records;
    const f = getRecordFloats();
    const q = Quat();
    const v = Vec3();
    for (const t of src.templates ?? []) {
      for (let i = 0; i < t.pages.length; ++i) placedPages.add(t.pages[i]);
      const lo = [Infinity, Infinity, Infinity];
      const hi = [-Infinity, -Infinity, -Infinity];
      for (let i = 0; i < t.pages.length; ++i) {
        const o = t.pages[i] * PagedRecordWords;
        if (r[o + 6] === 0) continue;
        for (let a = 0; a < 3; ++a) {
          if (f[o + 8 + a] < lo[a]) lo[a] = f[o + 8 + a];
          if (f[o + 12 + a] > hi[a]) hi[a] = f[o + 12 + a];
        }
      }
      if (!(hi[0] >= lo[0])) continue;
      const box = new Float64Array([Infinity, Infinity, Infinity, -Infinity, -Infinity, -Infinity]);
      const poses = t.copies.poses;
      // as the kernel places a point (`copyPoint`: t + R v), a corner at a time
      for (let k = 0, n = poses.length / 8; k < n; ++k) {
        const o = k * 8;
        Quat.set(q, poses[o + 4], poses[o + 5], poses[o + 6], poses[o + 7]);
        for (let c = 0; c < 8; ++c) {
          Vec3.set(v, c & 1 ? hi[0] : lo[0], c & 2 ? hi[1] : lo[1], c & 4 ? hi[2] : lo[2]);
          Vec3.transformQuat(v, v, q);
          for (let a = 0; a < 3; ++a) {
            const x = v[a] + poses[o + a];
            if (x < box[a]) box[a] = x;
            if (x > box[3 + a]) box[3 + a] = x;
          }
        }
      }
      for (let i = 0; i < t.pages.length; ++i) placedBoxes.set(t.pages[i], box);
      placedIds.set(box, placedIdCount++);
    }
  }
  /** whether a sync's changes move a template page's placed box (its copies, or a template page written or let go) */
  function changesPlacement(changes: PagedCullChanges) {
    if (changes.copies && changes.copies.length > 0) return true;
    if (placedPages.size === 0 && !paged.source.templates?.length) return false;
    const templatePages = new Set<number>();
    for (const t of paged.source.templates ?? [])
      for (let i = 0; i < t.pages.length; ++i) templatePages.add(t.pages[i]);
    for (const p of changes.written) if (templatePages.has(p) || placedPages.has(p)) return true;
    for (const p of changes.released) if (templatePages.has(p) || placedPages.has(p)) return true;
    return false;
  }
  /** the boxes of page `p`'s members (those in range) grown by its box (a template page's as placed), read once */
  function growBoxes(members: Int32Array, p: number) {
    const f = getRecordFloats();
    const o = p * PagedRecordWords;
    const placed = placedBoxes.get(p);
    const x0 = placed ? placed[0] : f[o + 8];
    const y0 = placed ? placed[1] : f[o + 9];
    const z0 = placed ? placed[2] : f[o + 10];
    const x1 = placed ? placed[3] : f[o + 12];
    const y1 = placed ? placed[4] : f[o + 13];
    const z1 = placed ? placed[5] : f[o + 14];
    const box = memberBoxes;
    const id = placed ? placedIds.get(placed)! : -1;
    for (let i = 0; i < members.length; ++i) {
      const m = members[i];
      if (m < 0 || m >= segmentCount) continue;
      if (placed) {
        if (memberPlaced[m] === id) continue;
        memberPlaced[m] = id;
      }
      const b = m * 6;
      if (x0 < box[b]) box[b] = x0;
      if (y0 < box[b + 1]) box[b + 1] = y0;
      if (z0 < box[b + 2]) box[b + 2] = z0;
      if (x1 > box[b + 3]) box[b + 3] = x1;
      if (y1 > box[b + 4]) box[b + 4] = y1;
      if (z1 > box[b + 5]) box[b + 5] = z1;
    }
  }
  /** the members whose sphere is to be set again, once each (a flag a member and their list: a pair a page's member) */
  let affectedFlags = new Uint8Array(0);
  let affectedList = new Int32Array(0);
  let affectedCount = 0;
  function markAffected(m: number) {
    if (affectedFlags[m]) return;
    affectedFlags[m] = 1;
    affectedList[affectedCount++] = m;
  }
  function emptyBox(m: number) {
    const b = m * 6;
    memberBoxes.fill(Infinity, b, b + 3);
    memberBoxes.fill(-Infinity, b + 3, b + 6);
    memberPlaced[m] = -1;
  }
  /** member `m`'s sphere from its box and reach */
  function setMemberSphere(m: number) {
    const o4 = m * 4;
    const b = m * 6;
    const box = memberBoxes;
    // none where it is in no page, or another object's of its store (`paged.reaches` below 0): no record predicted
    if (memberPageCounts[m] === 0 || !(box[b + 3] >= box[b]) || paged.reaches[m] < 0) {
      memberSpheres.fill(-1, o4, o4 + 4);
      return;
    }
    memberSpheres[o4] = (box[b] + box[b + 3]) / 2;
    memberSpheres[o4 + 1] = (box[b + 1] + box[b + 4]) / 2;
    memberSpheres[o4 + 2] = (box[b + 2] + box[b + 5]) / 2;
    memberSpheres[o4 + 3] =
      Math.hypot(box[b + 3] - box[b], box[b + 4] - box[b + 1], box[b + 5] - box[b + 2]) / 2 + (paged.reaches[m] ?? 0);
  }
  function setMemberSpheres(changes: PagedCullChanges) {
    const src = paged.source;
    if (affectedFlags.length !== segmentCount) {
      affectedFlags = new Uint8Array(segmentCount);
      affectedList = new Int32Array(segmentCount);
    }
    affectedCount = 0;
    const inRange = (m: number) => m >= 0 && m < segmentCount;
    const setPage = (p: number) => {
      const before = pageMembers[p];
      if (before) {
        for (let i = 0; i < before.length; ++i) {
          const m = before[i];
          if (!inRange(m)) continue;
          memberPageCounts[m] -= 1;
          pagePairs -= 1;
          if (memberPageCounts[m] === 0) emptyBox(m);
          else staleBoxes += 1;
          markAffected(m);
        }
      }
      const after = getPageMembers(p);
      pageMembers[p] = after;
      if (after) {
        growBoxes(after, p);
        for (let i = 0; i < after.length; ++i) {
          const m = after[i];
          if (!inRange(m)) continue;
          memberPageCounts[m] += 1;
          pagePairs += 1;
          markAffected(m);
        }
      }
    };
    // a template page's placed box another: all again (its members' boxes grown by the old one)
    const placement = changesPlacement(changes);
    if (spheresSource !== src || memberSpheres.length !== segmentCount * 4 || placement) {
      spheresSource = src;
      setPlacedBoxes();
      memberSpheres = new Float64Array(segmentCount * 4).fill(-1);
      memberBoxes = new Float64Array(segmentCount * 6);
      memberPlaced = new Int32Array(segmentCount);
      memberPageCounts = new Int32Array(segmentCount);
      for (let m = 0; m < segmentCount; ++m) emptyBox(m);
      pageMembers = [];
      staleBoxes = 0;
      pagePairs = 0;
      for (let p = 0; p < src.pageCount; ++p) setPage(p);
    } else {
      for (const p of changes.released) setPage(p);
      for (const p of changes.written) setPage(p);
      if (changes.members) for (const m of changes.members) if (inRange(m)) markAffected(m);
    }
    // as many boxes larger than their pages' as there are pairs: all again from the pages' members (their records'
    // boxes), its cost a pair a removal
    if (staleBoxes > Math.max(1024, pagePairs)) {
      UserTiming.span('cull: spheres again', () => {
        staleBoxes = 0;
        for (let m = 0; m < segmentCount; ++m) emptyBox(m);
        for (let p = 0; p < pageMembers.length; ++p) {
          const members = pageMembers[p];
          if (members) growBoxes(members, p);
        }
        for (let m = 0; m < segmentCount; ++m) setMemberSphere(m);
      });
    } else {
      for (let i = 0; i < affectedCount; ++i) setMemberSphere(affectedList[i]);
    }
    for (let i = 0; i < affectedCount; ++i) affectedFlags[affectedList[i]] = 0;
    affectedCount = 0;
  }

  /**
   * per block and segment whether it may draw: its member's sphere in the frustum and the level's range (the raster's
   * blocks as their levels' where the split is on, the ghost's in the frustum); a level's impostors none where the
   * raster takes all of it (`raster`: its member's largest sphere, by the largest scale uploaded, raster-sized at the
   * level's nearest distance, as the kernel's `rasterized` decides per instance: conservative). Why: inside a cell
   * every member's sphere is in view and the near levels' ranges, its records all predicted and nearly all empty
   */
  let predicted = new Uint8Array(0);
  /** the last prediction's view (`SharePart.predictAgain`) */
  let lastPredict: [Plane3D, Frustum3D, MergedRasterParams | undefined, Mat4] | undefined;
  function predictAgain() {
    if (!lastPredict) return;
    if (predictRecords(...lastPredict) || recordsCompact) setAllRecords();
  }
  /** the last prediction's array, written by the next */
  let predictedNext = new Uint8Array(0);
  /** `predicted` for a view; whether other than the last (the lists' records the last's: not made again) */
  function predictRecords(
    cameraPlane: Plane3D,
    frustum: Frustum3D,
    raster: MergedRasterParams | undefined,
    objectTransform: Mat4,
  ) {
    lastPredict = [cameraPlane, frustum, raster, objectTransform];
    const levels = levelBlocks();
    const blocks = recordBlocks();
    const before = predicted;
    predicted =
      predictedNext.length === blocks * segmentCount ? predictedNext.fill(0) : new Uint8Array(blocks * segmentCount);
    predictedNext = before;
    const sp = memberSpheres;
    const ranges = shared.stageRanges;
    const mapped = shared.mappedRanges;
    // as the kernel tests them: moved by the transient transform
    const t = objectTransform;
    const objectScale = Mat4.getMaxScaleOnAxis(t);
    const stageReaches = shared.stageReaches;
    const rows = shared.rows;
    const self = shared.parts.indexOf(part);
    for (let s = 0; s < segmentCount; ++s) {
      const o = s * 4;
      if (!(sp[o + 3] >= 0)) continue;
      const r =
        getPredictedRadius(sp[o + 3], paged.reaches[s] ?? 0, stageReaches[s] ?? 0, culler.maxScale) * objectScale;
      const x = t[0] * sp[o] + t[4] * sp[o + 1] + t[8] * sp[o + 2] + t[12];
      const y = t[1] * sp[o] + t[5] * sp[o + 1] + t[9] * sp[o + 2] + t[13];
      const z = t[2] * sp[o] + t[6] * sp[o + 1] + t[10] * sp[o + 2] + t[14];

      let inside = true;
      for (let i = 0; i < 6 && inside; ++i) {
        const { normal: n, constant } = frustum[i as 0];
        inside = n[0] * x + n[1] * y + n[2] * z + constant >= -r;
      }
      if (!inside) continue;
      const n = cameraPlane.normal;
      const d = n[0] * x + n[1] * y + n[2] * z + cameraPlane.constant;
      if (ghostRegion) {
        // its last stage's copies in the second block, the others in the first (and where it has no stages)
        const g = ghostBlock() * segmentCount + s;
        predicted[g] = 1;
        const count = levelCount > 0 && rows ? rows.members[s * PagedMemberRowWords + MemberInfo] & MemberCountMask : 0;
        const at = (s * levels + count - 1) * 2;
        if (count === 0 || mayReachLevel(d, r, ranges[at] ?? 0, ranges[at + 1] ?? Infinity)) {
          predicted[g + segmentCount] = 1;
        }
      }
      for (let j = 0; j < levels; ++j) {
        // its stage wanted where its instances may be at it, made or not (`StageMaking`)
        if (levelCount > 0) {
          const wlo = mapped[(s * levels + j) * 2] ?? 0;
          const whi = mapped[(s * levels + j) * 2 + 1] ?? Infinity;
          if (mayReachLevel(d, r, wlo, whi)) shared.want(s, j, Math.max(0, d - r));
        }
        // over the instances' spread (`LevelSpread`: the kernel's level by an instance's distance times its factor)
        // its region's distances (`PagedShare.stageRanges`: its ranges, and those of the stages it
        // is drawn for)
        const lo = ranges[(s * levels + j) * 2] ?? 0;
        const hi = ranges[(s * levels + j) * 2 + 1] ?? Infinity;
        if (levelCount > 0 && !mayReachLevel(d, r, lo, hi)) continue;
        // another object's stage: its record there draws it
        if (rows && s < rows.members.length / PagedMemberRowWords && getStageRowObject(rows, s, j) !== self) continue;
        // drawn by its object's class draw (`classLists`): its own record none, its raster's as any (the kernel's raster
        // regions not classed)
        const classed = !!rows && getStageRowClass(rows, s, j) >= 0;
        if (raster) {
          predicted[(levels + j) * segmentCount + s] = 1;
          // its instances' nearest distance at the level, their largest sphere
          const nearest = Math.max(d - r, levelCount > 0 ? lo / LevelSpreadMost : -Infinity);
          const largest = (rasterRows[s * 4 + Math.min(j, 3)] ?? 0) * culler.maxScale * objectScale * 1.001;
          // the near test by the raster's plane (the camera's own where the levels' is frozen)
          const pl = raster.plane;
          const own = (pl ? pl.normal[0] * x + pl.normal[1] * y + pl.normal[2] * z + pl.constant : d) - r;
          if (largest > 0 && own - largest > raster.near && isRasterSize(raster, largest, nearest)) continue;
        }
        if (!classed) predicted[j * segmentCount + s] = 1;
      }
    }
    let same = before.length === predicted.length;
    for (let i = 0; same && i < before.length; ++i) same = before[i] === predicted[i];
    return !same;
  }
  /** the lists' records: the predicted ones (`counts`: those the last read of the records counted instances in) */
  function setListRecords(counts: Uint32Array | undefined, of: MultiDrawBaseData[], firstBlock: number) {
    if (predicted.length !== recordBlocks() * segmentCount) return;
    recordsVersion += 1;
    for (let i = 0; i < of.length; ++i) {
      const l = of[i];
      const j = firstBlock + i;
      const records = new Uint32Array(segmentCount);
      let n = 0;
      const base = (j * segmentCount * stride) / 4;
      for (let s = 0; s < segmentCount; ++s) {
        if (!predicted[j * segmentCount + s]) continue;
        if (counts && counts[base + (s * stride) / 4 + 1] === 0) continue;
        records[n++] = s;
      }
      l.count = n;
      l.indirect = { ...l.indirect!, records: records.subarray(0, n), recordsVersion };
    }
  }
  /** every list's records (`first`, `second`: the reads of the records, the second phase's) */
  function setAllRecords(first?: Uint32Array, second?: Uint32Array) {
    const levels = levelBlocks();
    setListRecords(first, lists, 0);
    setListRecords(first, rasterLists, levels);
    setListRecords(first, ghostLists, ghostBlock());
    if (!first || second) {
      setListRecords(second, secondLists, 0);
      setListRecords(second, secondRasterLists, levels);
    }
  }
  /**
   * destroyed: the reads under way end where they land, none issued after (a read of a destroyed buffer submits a copy
   * from it, a validation error)
   */
  let destroyed = false;
  /** a still view's records read once: the lists then of those with instances alone */
  let recordsGeneration = 0;
  let recordsRead = -1;
  let recordsCompact = false;
  function compactRecords() {
    if (destroyed || recordsRead === recordsGeneration || recordsCompact || lists.length === 0) return;
    recordsRead = recordsGeneration;
    const generation = recordsGeneration;
    args.ref.value
      .readAsync(0, recordBlocks() * segmentCount * stride)
      .then(async (data) => {
        // `destroy` advances the generation too: the second phase's read not issued
        if (generation !== recordsGeneration) return;
        const second =
          secondDispatched && secondLists.length > 0 ? await secondArgs.readAsync(0, data.byteLength) : undefined;
        if (generation !== recordsGeneration) return;
        setAllRecords(new Uint32Array(data), second ? new Uint32Array(second) : undefined);
        recordsCompact = true;
      })
      // the predicted lists stay: the same image
      .catch(() => {});
  }

  /**
   * what a view drew told to the source's owner (`paged.wants`): the levels' records read back, where its version is
   * another or, a cull since, once a while (a moving view's); the records of the last cull submitted
   */
  let wantsVersion = -1;
  let wantsGeneration = -1;
  let wantsAt = 0;
  let wantsReading = false;
  /** the read back in flight (`whenTold`): whether what it read was told */
  let wantsRead: Promise<boolean> | undefined;
  function tellWants(lod: LodView) {
    const wants = paged.wants;
    if (destroyed || !wants || lists.length === 0 || segmentCount === 0) return;
    // an image's render: its view primed before it (`whenTold`), a tile's part of it not told
    if (lod.still) return;
    // a view not told (one read back at a time, a moving view's once a while): told again later, the last one
    // culled perhaps a still view's
    if (wantsReading) {
      wants.late?.();
      return;
    }
    const time = performance.now();
    const culled = wantsGeneration !== recordsGeneration;
    const moved = culled && time - wantsAt >= PagedWantsMs;
    if (wants.version === wantsVersion && !moved) {
      if (culled) wants.late?.();
      return;
    }
    readWants(wants, time);
  }
  /**
   * the records of the last cull read back (`args`, copied at the call: a cull after it is not read) and told to the
   * owner, after those of a read in flight; whether they were told (not: read again when next asked)
   */
  function readWants(wants: NonNullable<typeof paged.wants>, time: number): Promise<boolean> {
    const generation = recordsGeneration;
    wantsVersion = wants.version;
    wantsGeneration = generation;
    wantsAt = time;
    wantsReading = true;
    const blocks = Math.min(levelBlocks(), Math.max(1, levelCount));
    const count = segmentCount;
    const mapping = wants.mapping;
    const before = wantsRead;
    const copied = args.ref.value.readAsync(0, blocks * count * stride);
    const tell = async () => {
      const data = await copied.catch(() => undefined);
      await before;
      if (wantsRead === read) {
        wantsReading = false;
        wantsRead = undefined;
      }
      // the segments' members of other targets meanwhile: the next cull's told (a frame after it, `late`)
      if (destroyed) return false;
      const isOther = wants.mapping !== mapping;
      if (!data || isOther || count !== segmentCount) {
        if (wantsGeneration === generation) {
          wantsVersion = -1;
          wantsGeneration = -1;
        }
        if (isOther) wants.late?.();
        return false;
      }
      wants.tell(new Uint32Array(data), blocks, count, stride);
      return true;
    };
    const read: Promise<boolean> = tell();
    wantsRead = read;
    return read;
  }
  /**
   * the records of the last cull (a primed view's, `Renderer.primeView`) read back and told, not by a cull after it as
   * a frame's: whether they were. Read at the call, a read of an earlier cull's in flight or not: a frame drawn while
   * it is waited for may cull another view. None where told already, or another view's since (`viewLost`)
   */
  function whenTold(): Promise<boolean> | undefined {
    const wants = paged.wants;
    // culled (`seenGeneration`), drawn or not: a view primed before any was drawn has no lists yet
    if (destroyed || !wants || seenGeneration < 0 || segmentCount === 0 || viewLost) return undefined;
    // told or being told, by the wants as they are now (`version`: what may be made another since, a hold released)
    if (wantsGeneration === recordsGeneration && wantsVersion === wants.version) return wantsRead;
    // the records read for the lists too, where the view primed is culled as the one drawn next: not from its render
    // (an image's would be rendered again for a read it started)
    compactRecords();
    return readWants(wants, performance.now());
  }

  /** the merged values' cull version as `sync` last read it */
  let syncedCullVersion = -1;
  function sync() {
    UserTiming.span('cull: sync', syncPaged);
    ValueCell.updateIfChanged(culledValues.dLevelBand, shared.levelBand);
    syncCopyMarkers();
    syncCopyLayers();
    syncClassDefines();
  }
  function syncPaged() {
    const changes = paged.takeChanges();
    UserTiming.span('cull: upload', () => shared.sync(paged.source, changes, paged.reaches));
    const counts = segmentCount !== segments.count || levelCount !== getLevelCount();
    segmentCount = segments.count;
    levelCount = getLevelCount();
    part.levelCount = levelCount;
    shared.setShape();
    // the share's shape as it is now: this layout's (`ensureShape` after: nothing to lay out again)
    seenShape = shared.shapeVersion;
    rasterRegion = shared.raster;
    ghostRegion = shared.ghost;
    if (seenChanges.length !== segmentCount) {
      seenChanges = new Uint32Array(segmentCount);
      seenOffsets = new Float64Array(segmentCount).fill(NaN);
      writtenRecords = new Uint32Array(0);
    }
    const front = writePosesFront();
    const rows = writeRasterRows();
    const records = layoutRecords();
    if (records) recordsVersion += 1;
    // the members whose counts changed, and those whose records did (a span where not all)
    let changedChunks: Iterable<number> | undefined = counts ? undefined : changes.members;
    if (changedChunks && records) {
      if (!laidOut) changedChunks = undefined;
      else {
        const span = new Set(changedChunks);
        for (let m = laidOut[0]; m <= laidOut[1]; ++m) span.add(m);
        changedChunks = span;
      }
    }
    setChunkCapacity(changedChunks);
    UserTiming.span('cull: spheres', () => setMemberSpheres(changes));
    const members = changes.members;
    const cull = merged.cullVersion.ref.value !== syncedCullVersion;
    syncedCullVersion = merged.cullVersion.ref.value;
    // what the cull reads changed: its records cull again (`dataVersion`); not where nothing did (an update of the
    // markers alone: the frame's cull stands, the marking pass drawing its lists, `merged.ts`'s update)
    const stored =
      changes.written.length > 0 ||
      changes.released.length > 0 ||
      changes.runs.length > 0 ||
      changes.extras.length > 0 ||
      changes.grown ||
      (members?.size ?? 0) > 0;
    if (stored || counts || front || rows || records || cull) dataVersion += 1;
  }

  /** no levels' ranges: a member's stages its stage rows' (`PagedShare.writeStageRows`) */
  const noRanges = Mat4.zero();

  /** the lists of `levels`' uniforms over blocks from `firstBlock` of `buffer` */
  const blockLists = (levels: readonly MultiDrawBaseData[], buffer: StorageBuffer, firstBlock: number) =>
    levels.slice(0, levelBlocks()).map(
      (level, j): MultiDrawBaseData => ({
        firsts: EmptyInt,
        counts: EmptyInt,
        offsets: EmptyInt,
        instanceCounts: EmptyInt,
        baseVertices: EmptyInt,
        baseInstances: EmptyUint,
        count: segmentCount,
        uniforms: level.uniforms,
        indirect: { buffer, byteOffset: (firstBlock + j) * segmentCount * stride, indexed },
        // a raster list or one of the second phase as its level's, wherever it is among the lists drawn
        itemList: j,
      }),
    );

  /** the class draws' uniform (`uIsoClass`): the vertex stage reads a copy's surface's triangles */
  const isoClassOn = ValueCell.create(1);
  /**
   * the class lists of `levels` over `buffer`'s class records (a level's `StoreClasses` after the members'): a list
   * a level, a surface's unindexed, items' indexed (`particle-store.md` §2)
   */
  const classListsOf = (levels: readonly MultiDrawBaseData[], buffer: StorageBuffer): MultiDrawBaseData[] =>
    classRecordCount() === 0
      ? []
      : levels.slice(0, levelBlocks()).map(
          (level, j): MultiDrawBaseData => ({
            firsts: EmptyInt,
            counts: EmptyInt,
            offsets: EmptyInt,
            instanceCounts: EmptyInt,
            baseVertices: EmptyInt,
            baseInstances: EmptyUint,
            count: getClassSizes().length,
            uniforms: [...level.uniforms, ['uIsoClass', isoClassOn]],
            indirect: {
              buffer,
              byteOffset: recordBlocks() * segmentCount * stride + j * StoreClasses * classWords * 4,
              indexed: hasItemClasses,
            },
            itemList: j,
          }),
        );
  let classLists: MultiDrawBaseData[] = [];
  let secondClassLists: MultiDrawBaseData[] = [];
  /** the levels' lists and the raster's (the impostors drawing its instances where the raster does not) */
  let lists: MultiDrawBaseData[] = [];
  let rasterLists: MultiDrawBaseData[] = [];
  let listsLevels: readonly MultiDrawBaseData[] | undefined;
  let listsKey = '';
  function buildLists(levels: readonly MultiDrawBaseData[]) {
    const key = `${segmentCount},${levelCount},${args.ref.value.id},${rasterRegion},${recordBlocks()},${classRecordCount()},${getClassSizes().length}`;
    if (levels === listsLevels && key === listsKey) return;
    listsLevels = levels;
    listsKey = key;
    recordsVersion += 1;
    lists = blockLists(levels, args.ref.value, 0);
    classLists = classListsOf(levels, args.ref.value);
    rasterLists = rasterRegion ? blockLists(levels, args.ref.value, levelBlocks()) : [];
    setListRecords(undefined, lists, 0);
    setListRecords(undefined, rasterLists, levelBlocks());
    combined.clear();
  }
  /** the second phase's lists: over its records (its instances after the first's in the same regions) */
  let secondLists: MultiDrawBaseData[] = [];
  let secondRasterLists: MultiDrawBaseData[] = [];
  let secondKey = '';
  function buildSecondLists(levels: readonly MultiDrawBaseData[]) {
    const key = `${secondArgs.id},${listsKey}`;
    if (key === secondKey && secondLists.length > 0) return;
    secondKey = key;
    secondLists = blockLists(levels, secondArgs, 0);
    secondClassLists = classListsOf(levels, secondArgs);
    secondRasterLists = rasterRegion ? blockLists(levels, secondArgs, levelBlocks()) : [];
    setListRecords(undefined, secondLists, 0);
    setListRecords(undefined, secondRasterLists, levelBlocks());
    combined.clear();
  }
  /** the lists drawn, by what they are of (the same array while none is made again) */
  const combined = new Map<string, MultiDrawBaseData[]>();
  function getCombined(key: string, parts: () => MultiDrawBaseData[][]) {
    let c = combined.get(key);
    if (!c) {
      c = parts().flat();
      combined.set(key, c);
    }
    return c;
  }

  /** the ghost's lists: a block each (`blockLevel`), at every distance (the uniforms of their level's list, its range) */
  let ghostLists: MultiDrawBaseData[] = [];
  let ghostKey = '';
  let ghostLevels: readonly MultiDrawBaseData[] | undefined;
  const ghostLod = [ValueCell.create(Vec4()), ValueCell.create(Vec4())];
  const ghostLodLevel = [ValueCell.create(0), ValueCell.create(0)];
  function getGhostListsOf(levels: readonly MultiDrawBaseData[]) {
    const key = `${segmentCount},${levelCount},${args.ref.value.id},${ghostRegion},${rasterRegion},${levelBlocks()}`;
    if (key === ghostKey && levels === ghostLevels) return ghostLists;
    ghostKey = key;
    ghostLevels = levels;
    ghostLists = ghostRegion ? [getGhostList(levels, 0), getGhostList(levels, 1)] : [];
    setListRecords(undefined, ghostLists, ghostBlock());
    return ghostLists;
  }
  function getGhostList(levels: readonly MultiDrawBaseData[], block: number): MultiDrawBaseData {
    const j = ghostLevel(block > 0);
    const level = levels[Math.min(j, levels.length - 1)];
    const lodLevels = objectLevels();
    let uniforms: MultiDrawBaseData['uniforms'] = level?.uniforms ?? [];
    if (levelCount > 0 && lodLevels && level?.uniforms.length) {
      // the object's own coarsest: the store's other objects may have more levels (`levelBlocks`)
      const own = Math.min(j, lodLevels.length - 1);
      const lod = ghostLod[block];
      const lodLevel = ghostLodLevel[block];
      ValueCell.update(lod, Vec4.set(lod.ref.value, 0, Number.MAX_VALUE, 0, lodLevels[own][3]));
      // each member at its own level, items at their list's
      const ofMember = block > 0 ? GhostFarLevel : GhostNearLevel;
      ValueCell.updateIfChanged(lodLevel, itemLevels ? Math.min(own, MaxCullLevels - 1) : ofMember);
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
      indirect: { buffer: args.ref.value, byteOffset: (ghostBlock() + block) * segmentCount * stride, indexed },
      // its records its level's (`blockLevel`)
      itemList: j,
    };
  }

  /**
   * The clip objects cull the instances they clip whole (`getCullClipCount`), their centers with instance clipping
   * (`getInstanceClipCount`); where they changed set, true
   */
  const clipVersions = [-1, -1, -1, -1];
  function syncClip() {
    const count = getCullClipCount(values);
    const frame = values.uClipObjectFrame.ref.version;
    const shape = values.uClipObjectShape.ref.version;
    const instance = getInstanceClipCount(values) > 0 ? 1 : 0;
    const v = clipVersions;
    if (v[0] === count && v[1] === frame && v[2] === shape && v[3] === instance) return false;
    v[0] = count;
    v[1] = frame;
    v[2] = shape;
    v[3] = instance;
    const data = new Float32Array(Math.max(1, count) * ClipStorageVec4s * 4);
    if (count > 0) packStorageClipObjects(values, data);
    culler.setClip({ data, count, instance: instance > 0 });
    return true;
  }

  /** a block added (the raster's, the ghost's): the records laid out again, the lists made again */
  /** the records laid out by the share's shape where it changed (a level more, the raster's or the ghost's blocks) */
  function ensureShape() {
    if (seenShape === shared.shapeVersion) return false;
    seenShape = shared.shapeVersion;
    addBlocks(() => {
      rasterRegion = shared.raster;
      ghostRegion = shared.ghost;
    });
    dataVersion += 1;
    return true;
  }
  /** the cull's buffers as they are now and the records of its regions (`pyramid`: a second phase may follow) */
  function writeArgs() {
    ValueCell.updateIfChanged(poses, culler.poses);
    ValueCell.updateIfChanged(indices, culler.indices);
    ValueCell.updateIfChanged(argsValues.counts, culler.counts);
    ValueCell.updateIfChanged(argsValues.bases, culler.bases);
    ValueCell.updateIfChanged(argsValues.prior, culler.secondCounts);
    const levels = levelBlocks();
    const recordCount = recordBlocks() * segmentCount;
    ValueCell.updateIfChanged(argsValues.uRecordCount, recordCount);
    ValueCell.updateIfChanged(argsValues.uSegmentCount, segmentCount);
    ValueCell.updateIfChanged(argsValues.uLevels, levels);
    ValueCell.updateIfChanged(argsValues.uMemberCount, culler.culled ? culler.memberCount : 0);
    ValueCell.updateIfChanged(argsValues.uRasterLevels, rasterRegion ? levels : 0);
    ValueCell.updateIfChanged(argsValues.uIndexRoom, culler.indexRoom);
    // the first phase's layout, whatever phase ran last
    ValueCell.updateIfChanged(argsValues.uFirstsBase, 0);
    ValueCell.updateIfChanged(argsValues.uRoomsBase, culler.regionCount * 2);
    // the class records after the members' (`classLists`), each written: none drawn where the cull culled nothing or
    // had no class regions (its region -1), not the instances of a cull before
    const classRecords = classRecordCount();
    const self = shared.parts.indexOf(part);
    const classRegion = culler.culled && culler.classRegions > 0 && self >= 0 ? culler.classRegion(self) : -1;
    ValueCell.updateIfChanged(argsValues.uClassRecords, classRecords);
    ValueCell.updateIfChanged(argsValues.uClassRegion, classRegion);
    ValueCell.updateIfChanged(argsValues.uClassWords, recordCount * words);
    ValueCell.updateIfChanged(argsValues.uClassStride, classWords);
    compute.beginComputePass({ label: 'paged draw records' });
    dispatchItems(argsKernel!, recordCount + classRecords);
    compute.endComputePass();
    seenGeneration = shared.generation;
    secondDispatched = false;
    combined.clear();
  }
  /** another object's dispatch culled (`PagedShare.cull`): its records of that cull */
  function refresh() {
    if (!argsKernel || seenGeneration < 0) return;
    const laidOut = ensureShape();
    // another view than its last dispatch's: its lists that view's no more, dispatched again before drawn
    for (let i = 0; i < 28 && !viewLost; ++i) viewLost = dispatchedKey[i] !== shared.view[i];
    for (let i = 0; i < 16 && !viewLost; ++i) viewLost = dispatchedKey[51 + i] !== shared.view[28 + i];
    if (viewLost || laidOut) dispatchedKey.fill(NaN);
    // another object's dispatch made the stage rows again (another class or object of a stage): its records laid out
    // by them, not the ones before
    if (seenObjects !== shared.objectsVersion) layoutRecords();
    writeArgs();
    // records of another cull (with occlusion, other copies): lists compacted by the last read would leave out what
    // this cull draws, so the predicted lists until a read of these records
    recordsGeneration += 1;
    if (recordsCompact) {
      recordsCompact = false;
      setAllRecords();
    }
  }

  function addBlocks(add: () => void) {
    add();
    layoutRecords();
    setChunkCapacity();
    recordsVersion += 1;
    listsKey = '';
    ghostKey = '';
    secondKey = '';
  }

  let recordsVersion = 0;

  // laid out at once, as the merged culler (`update` syncs it after)
  sync();

  const rasterInput = (): MergedRasterInput => {
    const levels = levelBlocks();
    return {
      indices: indices.ref.value,
      data: poses.ref.value,
      records: args.ref.value,
      // read when the second phase is drawn: its dispatch grows them (the buffer of the first's let go)
      get secondRecords() {
        return secondArgs;
      },
      get secondDispatched() {
        return secondDispatched;
      },
      recordWords: words,
      levels,
      levelCount,
      lodLevels: objectLevels(),
      // the raster regions' slots (their rooms: the chunks' first capacity)
      instanceCount: culler.rasterRoom,
      segmentCount,
      chunkCapacity,
      // of the slots a frame's regions laid out again may hold (`paged-cull-relayout`), not of their rooms: the first
      // phase's finer chunks leave room for the copies the second finds
      leastChunks: getLeastChunksOfSlots(leastInstances, culler.rasterRoomMost),
      dispatchVersion,
      recordBase: levels * segmentCount,
    };
  };

  return {
    paged: true,
    kernels: PagedCullKernels,
    values: culledValues,
    identityBase: 0,
    setIdentityOrder: () => {},
    sync,
    get dataVersion() {
      return dataVersion;
    },
    areKernelsReady: kernelsReady,
    dispatch(
      cameraPlane,
      frustum,
      lod,
      pyramid,
      raster?: MergedRasterParams,
      _batch?,
      ghost = false,
      twoPhase = false,
      sharedView?,
    ) {
      syncCopyMarkers();
      syncCopyLayers();
      if (segmentCount === 0 || !kernelsReady()) return false;
      argsKernel ??= compute.createKernel(PagedCullArgsKernel, PagedCullArgsSchema, argsValues);
      // the raster's and the ghost's blocks laid out where first asked for (kept after), the share's shape
      if (raster) ownRaster = true;
      // of several objects the shape the view's, at its first dispatch (the raster's and the ghost's blocks where the
      // renderer draws them at all), not an object's asking later in the frame: culls of two shapes in one submission
      // mix their writes of the regions' firsts and rooms (written before the submission's commands, copied in order)
      if (sharedView && shared.parts.length > 1) {
        if ((sharedView.raster && !shared.raster) || (sharedView.ghost && !shared.ghost)) {
          shared.raster = shared.raster || !!sharedView.raster;
          shared.ghost = shared.ghost || sharedView.ghost;
          shared.shapeVersion += 1;
        }
      }
      shared.setRaster(part, !!raster);
      if (ghost && !shared.ghost) {
        shared.ghost = true;
        shared.shapeVersion += 1;
      }
      ensureShape();
      viewLost = false;
      // clipped instances culled: a change of the clip objects culls again
      if (syncClip()) dataVersion += 1;
      // a cull's instances past the frame's slots (not drawn): culled again (the room grown, or with a pyramid)
      if (culler.frameVersion !== seenFrameVersion) {
        seenFrameVersion = culler.frameVersion;
        dataVersion += 1;
      }
      // the members' stages for this view (the records predicted by their distances); a stage another object's now:
      // the records laid out again, culled again (their instance counts the kernel's)
      shared.writeStageRows(lod);
      // its programs' band by part as the rows now written are (`dLevelBand`): read where the cull wrote such a band,
      // never a frame late (the caller updates its render item where it changed)
      ValueCell.updateIfChanged(culledValues.dLevelBand, shared.levelBand);
      syncClassDefines();
      if (seenObjects !== shared.objectsVersion) {
        addBlocks(() => {});
        dataVersion += 1;
      }
      // the same view of the same data: the last dispatch's records stand
      const key = dispatchKey;
      for (let i = 0; i < 6; ++i) {
        const { normal, constant } = frustum[i as 0];
        key[i * 4] = normal[0];
        key[i * 4 + 1] = normal[1];
        key[i * 4 + 2] = normal[2];
        key[i * 4 + 3] = constant;
      }
      key[24] = cameraPlane.normal[0];
      key[25] = cameraPlane.normal[1];
      key[26] = cameraPlane.normal[2];
      key[27] = cameraPlane.constant;
      key.fill(0, 28, 44);
      key[44] = levelCount;
      key[45] = dataVersion;
      // a view culled without a pyramid culled again with one (an app's first frames: none built yet)
      key[46] = pyramid ? 1 : 0;
      key[47] = ghost ? 1 : 0;
      key[48] = raster?.radius ?? 0;
      key[49] = raster?.scale ?? 0;
      key[50] = raster?.near ?? 0;
      // the object's transient transform (a drag's preview): what is drawn moves, culled again
      const objectTransform = values.uObjectTransform.ref.value;
      key.set(objectTransform, 51);
      // a copy's coarse level by the view's pixels a unit (`LodView`)
      key[67] = lod.depthScale;
      key[68] = lod.pixelSize;
      // the copies' levels by a budget (`PagedCullView.maxInstances`): a new one culls again
      const maxInstances = paged.maxInstances ?? 0;
      key[69] = maxInstances;
      // the object's distance range: copies wholly outside it not selected
      const band = getObjectBand();
      key[70] = band?.[0] ?? 0;
      key[71] = band?.[1] ?? 0;
      let same = true;
      for (let i = 0; same && i < key.length; ++i) same = key[i] === dispatchedKey[i];
      // its records of the share's last cull (another object's dispatch may have culled since: `refresh` wrote them)
      if (same && seenGeneration === shared.generation) {
        compactRecords();
        tellWants(lod);
        return true;
      }
      // a moving view's: the cull before this one's
      tellWants(lod);
      dispatchedKey.set(key);
      recordsGeneration += 1;
      // this cull's told by a frame after it: one asked for, the view perhaps at rest from here on
      paged.wants?.late?.();
      const compacted = recordsCompact;
      recordsCompact = false;
      dispatchVersion += 1;
      const changed = predictRecords(cameraPlane, frustum, rasterRegion ? raster : undefined, objectTransform);
      // its own view's (not another's cull predicting it again: `predictAgain`)
      part.predictedAt = performance.now();
      if (changed || compacted) setAllRecords();
      shared.cull(
        part,
        {
          frustum,
          cameraPlane,
          levels: noRanges,
          levelCount,
          ghost,
          rasterRegions: rasterRegion,
          raster,
          objectTransform,
          pyramidToCome: twoPhase && !pyramid,
          secondPhase: twoPhase,
          coarse: getCoarse(lod, objectLevels()),
          maxInstances,
          band: getObjectBand(),
        },
        pyramid,
        lod,
        sharedView,
      );
      ghostDispatched = ghost;
      rasterDispatched = !!raster;
      writeArgs();
      return true;
    },
    get ghostDispatched() {
      return ghostDispatched;
    },
    getGhostLists: (levels) => getGhostListsOf(levels),
    get secondPending() {
      return isSecondPending();
    },
    get viewLost() {
      return viewLost;
    },
    whenTold,
    forgetTold() {
      wantsVersion = -1;
      wantsGeneration = -1;
    },
    dispatchSecond(pyramid) {
      if (!isSecondPending()) return false;
      part.secondDone = shared.generation;
      // once a cull, whichever object asks first; none to run: the first's cursors read (its rooms grown)
      if (!shared.cullSecond(pyramid) || !argsKernel) return false;
      // the second's records: its regions' counts and bases into records of the same draws
      const bytes = writtenRecords.byteLength;
      if (secondArgs.byteLength < bytes) {
        secondArgs.destroy();
        secondArgs = createBuffer(bytes, 'paged draw records, second phase');
        secondKey = '';
        secondTemplate = -1;
      }
      if (secondTemplate !== templateVersion) {
        if (secondTemplate < 0 || secondAll) secondArgs.write(writtenRecords);
        else writeSpan(secondArgs, writtenRecords, recordBlocks(), secondLo, secondHi);
        secondTemplate = templateVersion;
        secondAll = false;
        secondLo = segmentCount;
        secondHi = -1;
      }
      // the second's records: its cursors, its regions' firsts after the first's instances (`prior`)
      const first = { args: args.ref.value };
      ValueCell.update(argsValues.counts, culler.secondCounts);
      ValueCell.update(argsValues.prior, culler.counts);
      ValueCell.update(args, secondArgs);
      ValueCell.updateIfChanged(argsValues.uSecond, 1);
      ValueCell.updateIfChanged(argsValues.uFirstsBase, culler.firstsBase);
      ValueCell.updateIfChanged(argsValues.uRoomsBase, culler.roomsBase);
      compute.beginComputePass({ label: 'paged draw records, second phase' });
      dispatchItems(argsKernel, argsValues.uRecordCount.ref.value + argsValues.uClassRecords.ref.value);
      compute.endComputePass();
      ValueCell.updateIfChanged(argsValues.uSecond, 0);
      ValueCell.update(argsValues.counts, culler.counts);
      ValueCell.update(argsValues.prior, culler.secondCounts);
      ValueCell.update(args, first.args);
      secondDispatched = true;
      combined.clear();
      return true;
    },
    get secondDispatched() {
      return secondDispatched;
    },
    getSecondLists(levels, withRaster = true) {
      buildLists(levels);
      buildSecondLists(levels);
      const raster = withRaster && rasterRegion && ownRaster;
      return raster
        ? getCombined('second+raster', () => [secondLists, secondClassLists, secondRasterLists])
        : getCombined('second', () => [secondLists, secondClassLists]);
    },
    getLists(levels, withRaster = true) {
      buildLists(levels);
      const raster = withRaster && rasterRegion && ownRaster;
      // after a second phase both (a still view's next frames draw what it found too)
      if (!secondDispatched) {
        return raster
          ? getCombined('raster', () => [lists, classLists, rasterLists])
          : getCombined('first', () => [lists, classLists]);
      }
      buildSecondLists(levels);
      return raster
        ? getCombined('both+raster', () => [
            lists,
            classLists,
            rasterLists,
            secondLists,
            secondClassLists,
            secondRasterLists,
          ])
        : getCombined('both', () => [lists, classLists, secondLists, secondClassLists]);
    },
    getClassCounts(list) {
      const j = classLists.indexOf(list);
      const rows = shared.rows;
      if (j < 0 || !rows) return undefined;
      // the regions of the stages this object draws by class: their counts (`countClassed`, `paged-cull.wgsl.ts`)
      const self = shared.parts.indexOf(part);
      const levels = levelBlocks();
      const of: ClassCount[] = [];
      // nothing culled into them (no page left): the counts a cull's before, the records drawing none
      if (!culler.culled || culler.classRegions === 0) return { counts: culler.counts, of };
      for (let s = 0; s < segmentCount && s < rows.members.length / PagedMemberRowWords; ++s) {
        if (getStageRowObject(rows, s, j) !== self || getStageRowClass(rows, s, j) < 0) continue;
        of.push({ segment: s, word: s * levels + j });
      }
      return { counts: culler.counts, of };
    },
    getRasterInput: () => (rasterRegion && rasterDispatched ? rasterInput() : undefined),
    get recordsCompact() {
      return recordsCompact;
    },
    get recordsVersion() {
      return recordsVersion;
    },
    destroy() {
      destroyed = true;
      recordsGeneration += 1;
      copyMarkers.ref.value.destroy();
      copyLayers.ref.value.destroy();
      argsKernel?.destroy();
      shared.detach(part);
      args.ref.value.destroy();
      secondArgs.destroy();
    },
  };
}

/** the stage rows drawn by class (`StageClassShift`) */
function countClassedStages(stages: Uint32Array) {
  let n = 0;
  for (let i = StageFlags; i < stages.length; i += PagedStageRowWords) {
    if ((stages[i] >>> StageClassShift) & StageClassMask) n += 1;
  }
  return n;
}

/** whether a stage row's band is taken by each part's distance (`StageByShift`) */
function hasStageBy(stages: Uint32Array) {
  for (let i = StageFlags; i < stages.length; i += PagedStageRowWords) {
    if ((stages[i] >>> StageByShift) & StageByMask) return true;
  }
  return false;
}
