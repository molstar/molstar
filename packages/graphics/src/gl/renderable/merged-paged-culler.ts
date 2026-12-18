/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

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
import { MaxCullLevels, type OcclusionPyramid } from '../compute/cell-cull.js';
import {
  createPagedCuller,
  PagedCullArgsKernel,
  PagedCullArgsSchema,
  type PagedCullChanges,
  PagedCullKernels,
  type PagedCuller,
  type PagedCullSource,
  type PagedCullView,
  PagedLevelRowFloats,
  PagedPerParticleMembers,
  PagedRecordWords,
} from '../compute/paged-cull.js';
import { IndirectRecordBytes, type MultiDrawBaseData } from '../render-item.js';
import { getItemListPattern, type ItemIndexPattern } from '../quad-indices.js';
import { type LodLevelsValue, LodView } from '../renderable.js';
import { CulledPagedFlag, CulledSegmentVec4s, getCulledSegmentData } from '../culled-data.js';
import { ClipStorageVec4s, getCullClipCount, getInstanceClipCount, packStorageClipObjects } from '../clip-storage.js';
import type { DataArray } from './util.js';
import type { CulledValues, Merged, MergedInstanceSource, MergeRecord } from './merged.js';
import { isRasterSize, type MergedCuller, type MergedRasterInput, type MergedRasterParams } from './merged-culler.js';

// The culler of a merged object of a page store (`MergedInstanceSource.paged`): its instances'
// poses composed on the GPU as their pages are written, culled each frame into regions of their store indices by
// member and level (`paged-cull.ts`), a draw record a level and segment whose instance count and first instance a
// kernel writes from the regions (`paged-cull-args`). The poses a page store's `CulledData` (`CulledPagedFlag`: its
// header and segments, then a pose a store index), what the culled programs (`dCulledPaged`, a pose by the index at
// `instance_index`) and the sphere raster read, as the merged culler's. The records' blocks: the levels',
// the raster's (the levels' again, with its split), the ghost's. Nothing of the instances on the CPU: a view of its
// own culled on the GPU too (`Renderable.prepareCullView`), into the same buffers (the next frame's view culled again).

/** How often a store's objects asked for a view's cull, and how often one ran (a view of several objects once): for tests */
export const PagedShareCounts = { asked: 0, culled: 0 };

/** a moving view's draws told to a source's owner this often at most (`MergedInstanceSource.paged.wants`) */
const PagedWantsMs = 200;
const EmptyInt = new Int32Array(0);
const EmptyUint = new Uint32Array(0);

/**
 * a template's spacing in CSS pixels below which a copy draws it at a coarse level (a level coarser each halving: its
 * sample's spacing twice its level's before), `PagedCullView.coarse`
 */
export const PagedCoarsePixels = 4;

/** A store's object's part of the cull it shares (`PagedShare`) */
interface SharePart {
  /** by member its reach, below 0 where the member is another object's */
  readonly reaches: ArrayLike<number>;
  levelCount: number;
  /** its levels by an instance's nearest point (`PagedCullView.levelNearest`) */
  nearest: boolean;
  /** its last dispatch asked for the raster's split */
  raster: boolean;
  front: Uint32Array | undefined;
  rasterRows: Float32Array | undefined;
  readonly dataVersion: () => number;
  /** its levels' least distances and ends for `lod` (four each, from `o`) */
  readonly fillRanges: (lod: LodView, out: Float32Array, o: number) => void;
  /** its records of the cull another part ran (`view`: the cull's, `PagedShare.view`) */
  readonly refresh: () => void;
  /** the cull (`PagedShare.generation`) whose second phase it asked for */
  secondDone: number;
}

/**
 * The cull the objects of a page store share (`MergedInstanceSource.paged.shared`; an object of a store of one a
 * share of its own): one culler, the store's changes synced once, its regions of one shape (the most levels of the
 * objects, the raster's and the ghost's where any asked), a member's level ranges its object's (a row a member), the
 * poses' front and the raster rows a member's object's. A view is culled once: the first object's dispatch culls, the
 * others' find it culled and write their records; a cull that replaces one other objects wrote records of (a shape
 * or a split another asked for after) has them written again. Why: the poses (32 B a particle) and a cull a frame
 * were an object's each (particle-store.md §2)
 */
interface PagedShare {
  readonly culler: PagedCuller;
  readonly parts: SharePart[];
  /** the regions' shape: the levels (0 none), the raster's and the ghost's (kept once asked) */
  levels: number;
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
  setFront: (part: SharePart, front: Uint32Array) => void;
  setRasterRows: (part: SharePart, rows: Float32Array) => void;
  setRaster: (part: SharePart, raster: boolean) => void;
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

function createPagedShare(
  compute: ComputeContext,
  resources: GraphicsResources,
  token: NonNullable<NonNullable<MergedInstanceSource['paged']>['shared']> | undefined,
): PagedShare {
  const culler = createPagedCuller(compute, resources);
  const parts: SharePart[] = [];
  let storeVersion = 0;
  let rowsVersion = 0;
  let levelRows: Float32Array | undefined;
  let lastGhost = false;
  let secondResult: boolean | undefined;
  let firstEnded = true;
  const key = new Float64Array(6 * 4 + 4 + 16 + 20).fill(NaN);
  const next = new Float64Array(key.length);
  const ranges = new Float32Array(8);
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
  function writeFront() {
    if (parts.length === 1) {
      if (parts[0].front) culler.setPosesFront(parts[0].front);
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
  function writeRasterRows() {
    if (parts.length === 1) {
      if (parts[0].rasterRows) culler.setRasterRows(parts[0].rasterRows);
      return;
    }
    const n = memberCount();
    const rows = new Float32Array(Math.max(1, n) * 4);
    for (let m = 0; m < n; ++m) {
      const owner = ownerOf(m);
      // a member of an object the raster does not draw: none of its instances the raster's
      const from = owner?.raster ? owner.rasterRows : undefined;
      if (from && from.length >= m * 4 + 4) rows.set(from.subarray(m * 4, m * 4 + 4), m * 4);
    }
    culler.setRasterRows(rows);
    rowsVersion += 1;
  }
  /** a member's level ranges its object's for `lod` */
  function writeLevelRows(lod: LodView) {
    if (parts.length === 1) {
      if (levelRows) culler.setLevelRows(undefined);
      levelRows = undefined;
      return;
    }
    const n = memberCount();
    const rows = new Float32Array(n * PagedLevelRowFloats);
    const of = new Map<SharePart, Float32Array>();
    for (const p of parts) {
      const row = new Float32Array(PagedLevelRowFloats);
      p.fillRanges(lod, ranges, 0);
      row.set(ranges);
      row[8] = p.levelCount;
      row[9] = p.nearest ? 1 : 0;
      of.set(p, row);
    }
    for (let m = 0; m < n; ++m) {
      const owner = ownerOf(m);
      if (owner) rows.set(of.get(owner)!, m * PagedLevelRowFloats);
    }
    let same = levelRows?.length === rows.length;
    for (let i = 0; same && i < rows.length; ++i) same = rows[i] === levelRows![i];
    if (same) return;
    levelRows = rows;
    culler.setLevelRows(rows);
    rowsVersion += 1;
  }
  const share: PagedShare = {
    culler,
    parts,
    levels: 0,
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
        // a member another object's now: the front's and the rows' of its
        if (parts.length > 1) {
          writeFront();
          writeRasterRows();
        }
      }
    },
    setShape() {
      let levels = 0;
      for (const p of parts) levels = Math.max(levels, p.levelCount);
      if (levels === share.levels) return;
      share.levels = levels;
      share.shapeVersion += 1;
    },
    setFront(part, front) {
      part.front = front;
      writeFront();
    },
    setRasterRows(part, rows) {
      part.rasterRows = rows;
      writeRasterRows();
    },
    setRaster(part, raster) {
      if (raster && !share.raster) {
        share.raster = true;
        share.shapeVersion += 1;
      }
      if (part.raster === raster) return;
      part.raster = raster;
      if (parts.length > 1) writeRasterRows();
    },
    cull(part, own, pyramid, lod, shared) {
      const several = parts.length > 1;
      PagedShareCounts.asked += 1;
      writeLevelRows(lod);
      // of several objects: the share's shape, a member's ranges its row's, the split and the ghost the view's
      const view: PagedCullView = several
        ? {
            ...own,
            levelCount: share.levels,
            levelNearest: false,
            rasterRegions: share.raster,
            raster: share.raster ? shared?.raster : undefined,
            ghost: shared ? shared.ghost && share.ghost : lastGhost,
          }
        : own;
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
      k[55] = view.levelCount + (view.rasterRegions ? 16 : 0) + (view.levelNearest ? 32 : 0);
      // of several a member's ranges are its row's (`writeLevelRows`, in `rowsVersion`), the dispatching object's not read
      for (let i = 0; i < 8; ++i) k[56 + i] = several ? 0 : view.levels[i];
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

/** the view's pixels a unit for a copy's coarse level (`LodView`: perspective by depth, orthographic everywhere) */
function getCoarse(lod: LodView) {
  if (lod.depthScale > 0) return { scale: 1 / lod.depthScale, ortho: false, pixels: PagedCoarsePixels };
  if (lod.pixelSize > 0) return { scale: 1 / lod.pixelSize, ortho: true, pixels: PagedCoarsePixels };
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
    nearest: false,
    raster: false,
    front: undefined,
    rasterRows: undefined,
    dataVersion: () => dataVersion,
    fillRanges: (lod, out, o) => {
      const lodLevels = levelsOf(0);
      for (let j = 0; j < 4; ++j) {
        if (lodLevels && j < levelCount) LodView.getRange(lodLevels, j, lod, range);
        else range[0] = range[1] = 0;
        out[o + j] = range[0];
        out[o + 4 + j] = range[1];
      }
    },
    refresh: () => refresh(),
    secondDone: -1,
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
  const culledValues: CulledValues = {
    sCulledIndices: indices,
    sCulledData: poses,
    dCulled: ValueCell.create(true),
    dCulledPaged: ValueCell.create(true),
    sCopyMarkers: copyMarkers,
    dCopyMarkers: ValueCell.create(false),
    sCopyLayers: copyLayers,
    dCopyLayers: ValueCell.create(false),
  };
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
    uRoomsBase: ValueCell.create(0),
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
  /** the view of the last dispatch and the data's version: a still view culls nothing again (its records stand) */
  // the frustum, the camera plane, the level ranges, the rest, the raster's split, the transient transform, the view's
  // pixels a unit, the budget
  const dispatchedKey = new Float64Array(6 * 4 + 4 + 16 + 4 + 3 + 16 + 2 + 1).fill(NaN);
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
  const recordBlocks = () => ghostBlock() + (ghostRegion ? 1 : 0);
  /** the level of block `k` (a raster block its level's, the ghost's the coarsest) */
  const blockLevel = (k: number) => {
    const levels = levelBlocks();
    return k < levels ? k : k < ghostBlock() ? k - levels : levels - 1;
  };

  function getLevelCount() {
    const lodLevels = levelsOf(0);
    return lodLevels ? Math.min(lodLevels.length, MaxCullLevels) : 0;
  }

  /**
   * The draw records' words but the instance count and first instance (the kernel's): a level's draw count (a
   * member's levels' counts, its draws without), its first index or vertex; written where they changed
   */
  function layoutRecords() {
    const blocks = recordBlocks();
    const size = blocks * segmentCount * words;
    const itemLevel = getItemLevel();
    const memberItems = items ? merged.values.drawCountMax.ref.value / items.pattern.length : 0;
    const all =
      size !== writtenRecords.length || seenBlocks !== blocks * 16 + levelCount || seenItemLevel !== itemLevel;
    seenItemLevel = itemLevel;
    const records = all ? new Uint32Array(size) : writtenRecords;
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
        const level = memberLevels?.[blockLevel(k)];
        records[o] = level ? level[2] : draws;
        // the level's range of the member's indices or vertices (a mesh's levels), from its first
        const levelFirst = level?.[5] ?? 0;
        if (indexed && items && itemLevels) {
          // the pattern of the level's list, or the one drawn; the items the member's, from its first vertex
          const drawn = getItemListPattern(
            resources.limits,
            itemLevels.patterns,
            itemLevel,
            levelCount > 0,
            blockLevel(k),
            memberItems,
          );
          records[o] = (draws / items.pattern.length) * itemLevels.patterns[drawn].pattern.length;
          records[o + 3] = (segments.elementOffsets[s] / 4 / items.pattern.length) * items.verticesPerItem;
        } else if (indexed && items) {
          records[o + 3] =
            ((segments.elementOffsets[s] / 4 + levelFirst) / items.pattern.length) * items.verticesPerItem;
        } else if (indexed) {
          records[o + 2] = segments.elementOffsets[s] / 4 + levelFirst;
        } else {
          records[o + 2] = segments.drawBases[s] + levelFirst;
        }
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
    frontSegments = segmentCount;
    const data = getCulledSegmentData(segments, tSegment?.ref.value);
    const front = new Uint32Array(4 + segmentCount * CulledSegmentVec4s * 4);
    front.set([0, segmentCount, 1 + segmentCount * CulledSegmentVec4s, CulledPagedFlag]);
    front.set(new Uint32Array(data.buffer, data.byteOffset, Math.min(data.length, front.length - 4)), 4);
    shared.setFront(part, front);
    ValueCell.updateIfChanged(poses, culler.poses);
    return true;
  }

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
    shared.setRasterRows(part, rows);
    return true;
  }

  /** chunks of 64 spheres of all raster regions full (each member's instances at each level, `MergedRasterInput`) */
  let chunkCapacity = 0;
  /** the last `layoutRecords`' members whose records it wrote: a span, or all (undefined) */
  let laidOut: [number, number] | undefined;
  /** per member its chunks (`setChunkCapacity`): the capacity kept by the members that changed */
  let memberChunks = new Float64Array(0);
  /**
   * the raster's chunks at most (per member and level its instances times its chunks); `changed`: the members whose
   * counts changed alone (a step's: a few of thousands), else all (the records laid out again, other members)
   */
  function setChunkCapacity(changed?: Iterable<number>) {
    const counts = paged.source.pool.counts;
    const n = Math.min(segmentCount, paged.source.pool.count);
    const levels = levelBlocks();
    const chunksOf = (s: number) => {
      let c = 0;
      for (let j = 0; j < levels; ++j)
        c += Math.ceil(writtenRecords[(j * segmentCount + s) * words] / 6 / 64) * counts[s];
      return c;
    };
    if (!changed || memberChunks.length !== n) {
      memberChunks = new Float64Array(n);
      chunkCapacity = 0;
      for (let s = 0; s < n; ++s) chunkCapacity += memberChunks[s] = chunksOf(s);
      return;
    }
    for (const s of changed) {
      if (s < 0 || s >= n) continue;
      const c = chunksOf(s);
      chunkCapacity += c - memberChunks[s];
      memberChunks[s] = c;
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
  function predictRecords(
    cameraPlane: Plane3D,
    frustum: Frustum3D,
    raster: MergedRasterParams | undefined,
    objectTransform: Mat4,
  ) {
    const levels = levelBlocks();
    const blocks = recordBlocks();
    if (predicted.length !== blocks * segmentCount) predicted = new Uint8Array(blocks * segmentCount);
    predicted.fill(0);
    const sp = memberSpheres;
    // as the kernel tests them: moved by the transient transform
    const t = objectTransform;
    const objectScale = Mat4.getMaxScaleOnAxis(t);
    for (let s = 0; s < segmentCount; ++s) {
      const o = s * 4;
      if (!(sp[o + 3] >= 0)) continue;
      const r = sp[o + 3] * objectScale;
      const x = t[0] * sp[o] + t[4] * sp[o + 1] + t[8] * sp[o + 2] + t[12];
      const y = t[1] * sp[o] + t[5] * sp[o + 1] + t[9] * sp[o + 2] + t[13];
      const z = t[2] * sp[o] + t[6] * sp[o + 1] + t[10] * sp[o + 2] + t[14];

      let inside = true;
      for (let i = 0; i < 6 && inside; ++i) {
        const { normal: n, constant } = frustum[i as 0];
        inside = n[0] * x + n[1] * y + n[2] * z + constant >= -r;
      }
      if (!inside) continue;
      if (ghostRegion) predicted[ghostBlock() * segmentCount + s] = 1;
      const n = cameraPlane.normal;
      const d = n[0] * x + n[1] * y + n[2] * z + cameraPlane.constant;
      for (let j = 0; j < levels; ++j) {
        if (levelCount > 0 && (d + r < levelRanges[j * 4] || d - r >= levelRanges[j * 4 + 1])) continue;
        if (raster) {
          predicted[(levels + j) * segmentCount + s] = 1;
          // its instances' nearest distance at the level, their largest sphere
          const nearest = Math.max(d - r, levelCount > 0 ? levelRanges[j * 4] : -Infinity);
          const largest = (rasterRows[s * 4 + Math.min(j, 3)] ?? 0) * culler.maxScale * objectScale * 1.001;
          if (largest > 0 && nearest - largest > raster.near && isRasterSize(raster, largest, nearest)) continue;
        }
        predicted[j * segmentCount + s] = 1;
      }
    }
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
  function tellWants() {
    const wants = paged.wants;
    if (destroyed || !wants || wantsReading || lists.length === 0 || segmentCount === 0) return;
    const time = performance.now();
    const moved = wantsGeneration !== recordsGeneration && time - wantsAt >= PagedWantsMs;
    if (wants.version === wantsVersion && !moved) return;
    wantsVersion = wants.version;
    wantsGeneration = recordsGeneration;
    wantsAt = time;
    wantsReading = true;
    const blocks = Math.min(levelBlocks(), Math.max(1, levelCount));
    const count = segmentCount;
    args.ref.value
      .readAsync(0, blocks * count * stride)
      .then((data) => {
        wantsReading = false;
        if (!destroyed && count === segmentCount) wants.tell(new Uint32Array(data), blocks, count, stride);
      })
      .catch(() => {
        wantsReading = false;
      });
  }

  /** the merged values' cull version as `sync` last read it */
  let syncedCullVersion = -1;
  function sync() {
    UserTiming.span('cull: sync', syncPaged);
    syncCopyMarkers();
    syncCopyLayers();
  }
  function syncPaged() {
    const changes = paged.takeChanges();
    UserTiming.span('cull: upload', () => shared.sync(paged.source, changes, paged.reaches));
    const counts = segmentCount !== segments.count || levelCount !== getLevelCount();
    segmentCount = segments.count;
    levelCount = getLevelCount();
    part.levelCount = levelCount;
    part.nearest = !!levelsOf(0)?.ranges;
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

  /** the levels' distance ranges for `lod` (`LodView.getRange`), per level a column */
  const levelRanges = Mat4.zero();
  const range: number[] = [0, 0, 0];
  function setLevelRanges(lod: LodView) {
    Mat4.setZero(levelRanges);
    const lodLevels = levelsOf(0);
    for (let j = 0; j < levelCount; ++j) {
      LodView.getRange(lodLevels!, j, lod, range);
      levelRanges[j * 4] = range[0];
      levelRanges[j * 4 + 1] = range[1];
    }
  }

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

  /** the levels' lists and the raster's (the impostors drawing its instances where the raster does not) */
  let lists: MultiDrawBaseData[] = [];
  let rasterLists: MultiDrawBaseData[] = [];
  let listsLevels: readonly MultiDrawBaseData[] | undefined;
  let listsKey = '';
  function buildLists(levels: readonly MultiDrawBaseData[]) {
    const key = `${segmentCount},${levelCount},${args.ref.value.id},${rasterRegion}`;
    if (levels === listsLevels && key === listsKey) return;
    listsLevels = levels;
    listsKey = key;
    recordsVersion += 1;
    lists = blockLists(levels, args.ref.value, 0);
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

  /** the ghost's list: its block at the coarsest level, at every distance (the coarsest level list's uniforms, its range) */
  let ghostLists: MultiDrawBaseData[] = [];
  let ghostKey = '';
  let ghostLevels: readonly MultiDrawBaseData[] | undefined;
  const ghostLod = ValueCell.create(Vec4());
  const ghostLodLevel = ValueCell.create(0);
  function getGhostListsOf(levels: readonly MultiDrawBaseData[]) {
    const key = `${segmentCount},${levelCount},${args.ref.value.id},${ghostRegion},${rasterRegion}`;
    if (key === ghostKey && levels === ghostLevels) return ghostLists;
    ghostKey = key;
    ghostLevels = levels;
    const j = levelBlocks() - 1;
    const level = levels[Math.min(j, levels.length - 1)];
    const lodLevels = levelsOf(0);
    let uniforms: MultiDrawBaseData['uniforms'] = level?.uniforms ?? [];
    if (levelCount > 0 && lodLevels && level?.uniforms.length) {
      // the object's own coarsest: the store's other objects may have more levels (`levelBlocks`)
      const own = Math.min(j, lodLevels.length - 1);
      ValueCell.update(ghostLod, Vec4.set(ghostLod.ref.value, 0, Number.MAX_VALUE, 0, lodLevels[own][3]));
      ValueCell.updateIfChanged(ghostLodLevel, Math.min(own, 3));
      uniforms = level.uniforms.map(([name, cell]) =>
        name === 'uLod' ? ['uLod', ghostLod] : name === 'uLodLevel' ? ['uLodLevel', ghostLodLevel] : [name, cell],
      );
    }
    ghostLists = [
      {
        firsts: EmptyInt,
        counts: EmptyInt,
        offsets: EmptyInt,
        instanceCounts: EmptyInt,
        baseVertices: EmptyInt,
        baseInstances: EmptyUint,
        count: segmentCount,
        uniforms,
        indirect: { buffer: args.ref.value, byteOffset: ghostBlock() * segmentCount * stride, indexed },
        // its records the coarsest level's (`blockLevel`)
        itemList: j,
      },
    ];
    setListRecords(undefined, ghostLists, ghostBlock());
    return ghostLists;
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
    ValueCell.updateIfChanged(argsValues.uRoomsBase, culler.regionCount * 2);
    compute.beginComputePass({ label: 'paged draw records' });
    dispatchItems(argsKernel!, recordCount);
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
    writeArgs();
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
      lodLevels: levelsOf(0),
      // the raster regions' slots (their rooms: the chunks' first capacity)
      instanceCount: culler.rasterRoom,
      segmentCount,
      chunkCapacity,
      dispatchVersion,
      recordBase: levels * segmentCount,
      slotBase: 0,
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
      setLevelRanges(lod);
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
      key.set(levelRanges, 28);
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
      let same = true;
      for (let i = 0; same && i < key.length; ++i) same = key[i] === dispatchedKey[i];
      // its records of the share's last cull (another object's dispatch may have culled since: `refresh` wrote them)
      if (same && seenGeneration === shared.generation) {
        compactRecords();
        tellWants();
        return true;
      }
      // a moving view's: the cull before this one's
      tellWants();
      dispatchedKey.set(key);
      recordsGeneration += 1;
      recordsCompact = false;
      dispatchVersion += 1;
      predictRecords(cameraPlane, frustum, rasterRegion ? raster : undefined, objectTransform);
      setAllRecords();
      shared.cull(
        part,
        {
          frustum,
          cameraPlane,
          levels: levelRanges,
          levelCount,
          // levels that are draws of their own (a mesh's, a tube's): the vertex stage's test, here once
          levelNearest: !!levelsOf(0)?.ranges,
          ghost,
          rasterRegions: rasterRegion,
          raster,
          objectTransform,
          pyramidToCome: twoPhase && !pyramid,
          secondPhase: twoPhase,
          coarse: getCoarse(lod),
          maxInstances,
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
      compute.beginComputePass({ label: 'paged draw records, second phase' });
      dispatchItems(argsKernel, argsValues.uRecordCount.ref.value);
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
      return raster ? getCombined('second+raster', () => [secondLists, secondRasterLists]) : secondLists;
    },
    getLists(levels, withRaster = true) {
      buildLists(levels);
      const raster = withRaster && rasterRegion && ownRaster;
      // after a second phase both (a still view's next frames draw what it found too)
      if (!secondDispatched) return raster ? getCombined('raster', () => [lists, rasterLists]) : lists;
      buildSecondLists(levels);
      return raster
        ? getCombined('both+raster', () => [lists, rasterLists, secondLists, secondRasterLists])
        : getCombined('both', () => [lists, secondLists]);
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
