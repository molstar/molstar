/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ValueCell } from '@molstar/core/util';
import { now } from '@molstar/core/util/now';
import { Sphere3D } from '@molstar/core/math/geometry/primitives/sphere3d';
import { Frustum3D } from '@molstar/core/math/geometry/primitives/frustum3d';
import { Plane3D } from '@molstar/core/math/geometry/primitives/plane3d';
import { getDrawnBoundingSphere } from './util.js';
import {
  type CullValues,
  type LodLevelsValue,
  LevelSpreadLeast,
  LevelSpreadMost,
  LodView,
  type MemberGrid,
} from '../renderable.js';
import type { MergeRecord } from './merge-key.js';
import type { MergedCuller } from './merged-culler.js';
import type { Merged } from './merged.js';

/**
 * The members of a merged object whose levels of detail (ranges of their indices, `LodLevelsValue.ranges`) their owner
 * makes as a view wants them, a coarser one drawn in a missing one's place till then: a cull tells the members in its
 * frustum and in the object's lod range and the level its view draws of each, by their bounding spheres (a member's
 * instances together: its nearest point's level), where the view or `version` changed: those that want a finer level
 * than they have (to make) and those that have a finer one than the coarsest (in use: the others' the owner may let
 * go). The owner's to write; read as a frame is culled
 */
export interface MergedWants {
  /** by member, the finest level it has: 0 for every level */
  readonly finest: Uint8Array;
  /** how many members lack a level or may be let go one: none, nothing tested */
  count: number;
  /** advanced by the owner where it wrote `finest` */
  version: number;
  /**
   * the levels a member's is told by where not its own (ranges, `LodLevelsValue.ranges`): an owner that holds the
   * members' other levels in other objects (a level a geometry of its own), told every member a view draws with
   * `finest` 0
   */
  levels?: LodLevelsValue;
  /**
   * a member's own levels it is told by (as many as `levels`, its starts its own: a target's far level by its size),
   * `levels` where none
   */
  memberLevels?(member: number): LodLevelsValue | undefined;
  /**
   * a member of many instances told by its nearest instance in the view (its level by that one's distance), not by
   * the bounds of them all: one geometry placed many times over a scene (a particle target)
   */
  byInstance?: boolean;
  /**
   * every instance in view is drawn by its member at some level (a member's levels its own, `LodLevelsValue.own`): where
   * the object is culled on the GPU, told by the nearest instances it drew, read back (`MergedCuller.nearest`), a cull
   * later and without those hidden; else by a search of the instances on the CPU (`byInstance`)
   */
  drawn?: boolean;
  /**
   * with `drawn`: advanced by the owner where it wrote members' cells but the observed ones (`Merged.memberCells`) and
   * their levels of detail. While it is the same a sync reads the members whose cells of those changed alone, not all
   * (a level made or let go: one of thousands, several a frame while a view moves)
   */
  records?: ValueCell<number>;
  /**
   * told where a view was not looked at (by instance: every instance of every member read, so a moving view's once a
   * while, `MergedWantsTimes`): its owner has it told again if no later view is (a view that stopped there)
   */
  late?(): void;
  /** a view the object is culled for, before its wants (told or not: every view that is another) */
  view?(cameraPlane: Plane3D, frustum: Frustum3D, lod: LodView): void;
  /**
   * set by the owner where the members' geometry is another since the last sync by levels it made alone: appended to
   * the object's arrays then, not the object laid out whole; unset by the sync
   */
  made: boolean;
  /**
   * the members a view draws that want a finer level than they have or have a finer one than the coarsest, the levels
   * it draws of them and their distances from its camera plane; with none too (a view told: the others' unused)
   */
  want(members: readonly number[], levels: readonly number[], distances: readonly number[]): void;
  /**
   * settles once what the views told so far want is made and drawn, or given up (`Renderable.whenViewMade`); none:
   * nothing being made
   */
  whenMade?(): Promise<void> | undefined;
  /**
   * what was made as views wanted let go, a coarser level drawn in its place, nothing told so far wanted any more
   * (`Renderable.letGoViewMade`; `whenMade` waits for it)
   */
  letGoAll?(): void;
  /**
   * the values of a member's finest geometry made where that is not its own (its levels' surfaces the owner's,
   * `LodLevelsValue.isoBases`), over its own: what reads the members one by one reads that (`getFinestMergedMembers`)
   */
  finestValues?(member: number): { readonly [k: string]: ValueCell<any> } | undefined;
}

/**
 * The times a view's wants wait (ms): `byInstanceMs`, how often a moving view's wants are told by instance at most
 * (`MergedWants.byInstance`); `retellMs`, how long before a view not told is told again (`PagedWants.late`, by the
 * wants' owner). Shorter in a test that waits for them (and set back after it)
 */
export const MergedWantsTimes = { byInstanceMs: 100, retellMs: 150 };

/** What a merged renderable's wants (`createMergedWantsTeller`) read of it */
export interface MergedWantsHost {
  readonly merged: Merged;
  readonly members: readonly MergeRecord[];
  /** the members' cells culling reads (`memberCull`) */
  readonly memberCull: readonly CullValues[];
  readonly culler: MergedCuller | undefined;
  /** culled on the GPU for the sphere raster alone */
  readonly rasterOnly: boolean;
  getMemberGrid(i: number): MemberGrid | undefined;
  getCutSpheres(i: number): Float32Array;
  getCutSpreads(i: number): Float32Array;
}

/**
 * The members a view wants at a finer level than they have told their owner (`MergedWants`): by the CPU's test of the
 * bounds as drawn (`tellWants`), or by what the GPU culled (`MergedWants.drawn`, `dispatchTold`)
 */
export function createMergedWantsTeller(host: MergedWantsHost) {
  const { merged, members, memberCull, culler, rasterOnly, getMemberGrid, getCutSpheres, getCutSpreads } = host;
  const { uLod } = merged.values;

  const instanceSphere = Sphere3D();
  /**
   * The least distance from the camera plane of the `count` instances (`spheres`: x, y, z, radius each) the frustum
   * holds, each times its factor (`spreads`, `LevelSpread`; none: 1), Infinity with none; not looked for under `enough`
   * (the first found under it given). With `own` (a member's grid, `getMemberGrid`) by its batches and cells, those
   * that may hold a nearer one alone: a member of many copies is looked at every told view
   */
  function getNearestInstance(
    spheres: Float32Array,
    count: number,
    cameraPlane: Plane3D,
    frustum: Frustum3D,
    enough: number,
    spreads: Float32Array | undefined,
    own?: MemberGrid,
  ) {
    const { normal, constant } = cameraPlane;
    const nx = normal[0];
    const ny = normal[1];
    const nz = normal[2];
    const { center } = instanceSphere;
    let best = Infinity;
    const least = spreads ? LevelSpreadLeast : 1;
    const isNearer = (x: number, y: number, z: number, r: number) => {
      const near = nx * x + ny * y + nz * z + constant - r;
      // not nearer by the least factor, or behind the camera plane whole
      if (near * least >= best || near + 2 * r < 0) return false;
      center[0] = x;
      center[1] = y;
      center[2] = z;
      instanceSphere.radius = r;
      return Frustum3D.intersectsSphere3D(frustum, instanceSphere);
    };
    const order = own?.order;
    const look = (begin: number, end: number) => {
      for (let k = begin; k < end; ++k) {
        const slot = order ? order[k] : k;
        const o = slot * 4;
        const r = spheres[o + 3];
        const near = Math.max(nx * spheres[o] + ny * spheres[o + 1] + nz * spheres[o + 2] + constant - r, 0);
        const d = near * (spreads ? spreads[slot] : 1);
        if (d >= best || !isNearer(spheres[o], spheres[o + 1], spheres[o + 2], r)) continue;
        best = d;
        if (best < enough) return true;
      }
      return false;
    };
    if (!own || own.grid.batchCount === 0) {
      look(0, count);
      return best;
    }
    const { cellOffsets, cellSpheres, batchOffsets, batchSpheres, batchCount } = own.grid;
    for (let b = 0; b < batchCount; ++b) {
      const cBegin = batchOffsets[b];
      const cEnd = batchOffsets[b + 1];
      if (cEnd === cBegin) continue;
      const o = b * 4;
      if (!isNearer(batchSpheres[o], batchSpheres[o + 1], batchSpheres[o + 2], batchSpheres[o + 3])) continue;
      for (let c = cBegin; c < cEnd; ++c) {
        const begin = cellOffsets[c];
        const end = cellOffsets[c + 1];
        if (end === begin) continue;
        const q = c * 4;
        if (cEnd - cBegin > 1 && !isNearer(cellSpheres[q], cellSpheres[q + 1], cellSpheres[q + 2], cellSpheres[q + 3]))
          continue;
        if (look(begin, Math.min(end, count))) return best;
      }
    }
    return best;
  }

  const wantedMembers: number[] = [];
  const wantedLevels: number[] = [];
  const wantedDistances: number[] = [];
  const wantedRange: number[] = [0, 0];
  const wantedEnds: number[] = [];
  let wantsView = -1;
  let wantsVersion = -1;
  let wantsObject = -1;
  let wantsTime = -Infinity;
  /**
   * the members this view wants at a finer level than they have (`MergedWants`) told their owner: once a view, a
   * version of them and a transient transform (a still frame tells none again), however the object is culled (their
   * test here, on the CPU, by the bounds as drawn)
   */
  function tellWants(cameraPlane: Plane3D, frustum: Frustum3D, lod: LodView, force = false) {
    const wants = merged.wants;
    if (!wants || wants.count === 0 || tellsCulled) return;
    // an image's render: its view primed before it (`Renderer.primeView`), a tile's part of it not told
    if (lod.still && !force) return;
    const object = merged.values.uObjectTransform.ref.version;
    // a primed view's version not compared yet (at a cull): told whatever it is
    if (
      !force &&
      lod.version !== 0 &&
      lod.version === wantsView &&
      wants.version === wantsVersion &&
      object === wantsObject
    ) {
      return;
    }
    if (wants.byInstance) {
      const time = now();
      // a primed view told whatever the time: an image waits for what it wants made
      if (!force && wants.version === wantsVersion && time - wantsTime < MergedWantsTimes.byInstanceMs) {
        wants.late?.();
        return;
      }
      wantsTime = time;
    }
    // a primed view's version is the view culled before it: the next cull's view told again whatever its version
    wantsView = force ? -1 : lod.version;
    wantsVersion = wants.version;
    wantsObject = object;
    const levels = wants.levels ?? (merged.cullLevels()?.ref.value as LodLevelsValue | undefined);
    if (!levels?.ranges) return;
    // where each level ends, by the distance of a member's nearest point times its factor (as the vertex stage draws
    // an instance, `LevelSpread`): by the least factor where not its instances' own
    const least = lod.spread ? LevelSpreadLeast : 1;
    wantedEnds.length = 0;
    for (let j = 0; j < levels.length; ++j) wantedEnds.push(LodView.getRange(levels, j, lod, wantedRange)[1]);
    const objectEnds = wantedEnds.slice();
    const { finest } = wants;
    const coarsest = levels.length - 1;
    const [minDistance, maxDistance] = uLod.ref.value;
    const hasLod = minDistance !== 0 || maxDistance !== 0;
    wantedMembers.length = 0;
    wantedLevels.length = 0;
    wantedDistances.length = 0;
    for (let i = 0, il = Math.min(members.length, finest.length); i < il; ++i) {
      // as drawn: moved by a transient transform (a drag), as culling tests it
      const b = getDrawnBoundingSphere(memberCull[i]);
      const d = Plane3D.distanceToPoint(cameraPlane, b.center);
      if (hasLod && (d + b.radius < minDistance || d - b.radius > maxDistance)) continue;
      // a member's own ends (`MergedWants.memberLevels`), the object's otherwise
      const own = wants.memberLevels?.(i);
      for (let j = 0; j <= coarsest; ++j) {
        wantedEnds[j] =
          own && own.length === levels.length ? LodView.getRange(own, j, lod, wantedRange)[1] : objectEnds[j];
      }
      const bound = Math.max(d - b.radius, 0);
      let nearest = bound * least;
      let level = 0;
      while (level < coarsest && nearest >= wantedEnds[level]) level++;
      // neither wanted finer nor a finer one in use
      if (level >= finest[i] && finest[i] >= coarsest) continue;
      if (!Frustum3D.intersectsSphere3D(frustum, b)) continue;
      const count = members[i].instanceCount.ref.value;
      if (wants.byInstance && count > 1) {
        // no nearer than the bounds', nor of use past the finest level's end
        const own = getMemberGrid(i);
        const spheres = getCutSpheres(i);
        // of rows composed in the shader too, whose factor may differ within a hair of an eighth of an Å: such an
        // instance then at the next coarser level made
        const spreads = lod.spread ? getCutSpreads(i) : undefined;
        const enough = Math.max(nearest, wantedEnds[0]);
        nearest = getNearestInstance(spheres, count, cameraPlane, frustum, enough, spreads, own);
        if (nearest === Infinity || (hasLod && nearest > maxDistance * (lod.spread ? LevelSpreadMost : 1))) continue;
        while (level < coarsest && nearest >= wantedEnds[level]) level++;
        if (level >= finest[i] && finest[i] >= coarsest) continue;
      } else if (count === 1 && lod.spread) {
        nearest = bound * getCutSpreads(i)[0];
        while (level < coarsest && nearest >= wantedEnds[level]) level++;
        if (level >= finest[i] && finest[i] >= coarsest) continue;
      }
      wantedMembers.push(i);
      wantedLevels.push(level);
      wantedDistances.push(nearest);
    }
    wants.want(wantedMembers, wantedLevels, wantedDistances);
  }

  /** told by what the GPU culled (`MergedWants.drawn`), not by `tellWants` */
  const tellsCulled = !!culler?.nearest && !rasterOnly;
  /** the view of the last cull (`culler.nearest`), and whether it is a frame's: none but `whenCullTold` tells others */
  const culledLod = LodView();
  let culledView = false;
  let culledVersion = -1;
  let culledWants = -1;
  let culledTime = -Infinity;
  /** the read back in flight: whether what it read was told */
  let culledRead: Promise<boolean> | undefined;
  let destroyed = false;
  /**
   * the last cull told (`MergedWants.drawn`), called before the next: where it is another or the wants' version is, one
   * read back at a time and a moving view's once a while; those left out told later (`MergedWants.late`)
   */
  function tellCulled() {
    const wants = merged.wants;
    if (!tellsCulled || !wants || wants.count === 0 || !culledView || culledLod.still) return;
    const isOther = culler!.nearest!.version !== culledVersion;
    if (!isOther && wants.version === culledWants) return;
    if (culledRead || (wants.version === culledWants && now() - culledTime < MergedWantsTimes.byInstanceMs)) {
      wants.late?.();
      return;
    }
    readCulled(wants);
  }
  /**
   * the last cull read back (copied at the call: a cull after it is not read) and told, after a read in flight; whether
   * it was told (not: read again when next asked)
   */
  function readCulled(wants: MergedWants): Promise<boolean> {
    const nearest = culler!.nearest!;
    const { version } = nearest;
    culledVersion = version;
    culledWants = wants.version;
    culledTime = now();
    const lod = { ...culledLod };
    const before = culledRead;
    const copied = nearest.read();
    const tell = async () => {
      const distances = await copied.catch(() => undefined);
      await before;
      if (culledRead === read) culledRead = undefined;
      if (destroyed || !distances || distances.length !== members.length) {
        if (culledVersion === version) culledVersion = -1;
        return false;
      }
      wantCulled(wants, distances, lod);
      // a cull since, the view perhaps at rest from it on
      if (nearest.version !== culledVersion) wants.late?.();
      return true;
    };
    const read: Promise<boolean> = tell();
    culledRead = read;
    return read;
  }
  /** the levels of the members' nearest instances drawn, by the members' own ends, as `tellWants` */
  function wantCulled(wants: MergedWants, distances: Float32Array, lod: LodView) {
    const levels = wants.levels ?? (merged.cullLevels()?.ref.value as LodLevelsValue | undefined);
    if (!levels?.ranges) return;
    const coarsest = levels.length - 1;
    wantedMembers.length = 0;
    wantedLevels.length = 0;
    wantedDistances.length = 0;
    for (let i = 0, il = Math.min(members.length, wants.finest.length); i < il; ++i) {
      const d = distances[i];
      if (d === Infinity) continue;
      const own = wants.memberLevels?.(i);
      const of = own && own.length === levels.length ? own : levels;
      let level = 0;
      while (level < coarsest && d >= LodView.getRange(of, level, lod, wantedRange)[1]) level++;
      if (level >= wants.finest[i] && wants.finest[i] >= coarsest) continue;
      wantedMembers.push(i);
      wantedLevels.push(level);
      wantedDistances.push(d);
    }
    wants.want(wantedMembers, wantedLevels, wantedDistances);
  }
  /**
   * the last cull (a primed view's, `Renderer.primeView`) told, whatever its time: whether it was. Read at the call, a
   * read of an earlier one in flight or not: a frame drawn while it is waited for may cull another view. None where told
   * already
   */
  function whenCullTold(): Promise<boolean> | undefined {
    const wants = merged.wants;
    if (!wants || wants.count === 0 || destroyed) return undefined;
    // by the wants as they are now (`version`: what may be made another since, a hold released)
    if (culler!.nearest!.version === culledVersion && wants.version === culledWants) return culledRead;
    return readCulled(wants);
  }
  /** `dispatch` the culler's, the cull before it told first; `isFrame`: the view a frame's, told by the next cull */
  function dispatchTold(lod: LodView, isFrame: boolean, dispatch: () => boolean) {
    if (!tellsCulled) return dispatch();
    tellCulled();
    const before = culler!.nearest!.version;
    const done = dispatch();
    if (culler!.nearest!.version !== before) {
      Object.assign(culledLod, lod);
      culledView = isFrame;
      if (isFrame && !lod.still) merged.wants?.late?.();
    }
    return done;
  }

  return {
    tellWants,
    tellsCulled,
    whenCullTold,
    dispatchTold,
    /** the same cull told again after it (`Renderable.letGoViewMade`) */
    forgetCulled() {
      culledVersion = -1;
    },
    destroy() {
      destroyed = true;
    },
  };
}
