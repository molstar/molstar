/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { Frustum3D } from '@molstar/core/math/geometry/primitives/frustum3d';
import type { Plane3D } from '@molstar/core/math/geometry/primitives/plane3d';
import { Mat4 } from '@molstar/core/math/linear-algebra';
import {
  getStageClass,
  MemberCountMask,
  MemberFirst,
  MemberInfo,
  PagedMemberRowWords,
  PagedStageRowWords,
  StageAnchor,
  StageFlags,
  StageMade,
  StageObject,
} from '../compute/paged-stages.js';
import { getLevelSpreadLeast, getLevelSpreadMost } from '../renderable.js';
import { isRasterSize, type MergedRasterParams } from './merged-culler.js';
import { getPredictedRadius, type StoreStageRows } from './paged-stage-rows.js';

// The records of a page store's object that may draw in a view, predicted on the CPU for each of its members and their
// stages, a frame of a moving camera each (a list's three layers of 5,600 members: 17,000 members, 81,000 stages). So a
// stage's words are read here from its row, once, not by the rows' getters. Why: five calls a stage took 4 ms a frame.

/** What the records of a store's object are predicted from (`predictStoreRecords`) */
export interface StorePredictObject {
  /** the store's members (segments) */
  readonly count: number;
  /** by member its sphere (`x`, `y`, `z`, radius with its reach), the radius below 0 where it has none here */
  readonly spheres: ArrayLike<number>;
  /** by member its reach */
  readonly reaches: ArrayLike<number>;
  /** the instances' largest scale */
  readonly maxScale: number;
  /** by member the largest sphere of its first four levels, four each (the raster's size test) */
  readonly rasterRows: ArrayLike<number>;
  /** the object's levels, 0 none: its members drawn at every distance */
  readonly levelCount: number;
  /** the blocks of the levels' records, the raster's as many after them; the ghost's two from `ghostBlock`, -1 none */
  readonly levels: number;
  readonly hasRaster: boolean;
  readonly ghostBlock: number;
  /** the blocks of the cut copies' records from this one, as many as the levels', -1 none */
  readonly cutBlock: number;
  /** clip objects may cut its copies, at any distance; else the near plane alone */
  readonly isClipped: boolean;
  /** the stages' rows as last written, and what is told of them (`StoreStageRows`) */
  readonly rows: StoreStageRows | undefined;
  readonly ranges: ArrayLike<number>;
  readonly mapped: ArrayLike<number>;
  readonly stageReaches: ArrayLike<number>;
  /** the object whose stages it draws (`StageObject`) */
  readonly self: number;
  /** draws that object's finest stage beside it: no ghost, nothing wanted */
  readonly isCompanion: boolean;
  /** a made stage is let go once not wanted: wanted as long as it is reached, else only until made */
  readonly keepsWants: boolean;
  /** stage `j` of member `m` wanted (`StageMaking.want`), the nearest instance at `distance` */
  readonly want: (m: number, j: number, distance: number) => void;
}

export interface StorePredictView {
  readonly cameraPlane: Plane3D;
  readonly frustum: Frustum3D;
  /** with the raster's split */
  readonly raster: MergedRasterParams | undefined;
  readonly objectTransform: Mat4;
  /** `LodView.spread` */
  readonly spread: number;
  /** the object's distance range */
  readonly band: readonly [min: number, max: number];
}

const planes = new Float64Array(24);

/**
 * Per block and member whether its record may draw, 1 into `out` (zeroed): its member's sphere in the frustum and the
 * level's range (the raster's blocks as their levels' where the split is on, the ghost's in the frustum); a level's
 * impostors none where the raster takes all of it (its member's largest sphere, by the largest scale uploaded,
 * raster-sized at the level's nearest distance, as the kernel's `rasterized` decides per instance: conservative). Why:
 * inside a cell every member's sphere is in view and the near levels' ranges, its records all predicted and nearly all
 * empty. The stages reached are wanted: those not made, or all but the anchor (`keepsWants`). The cut copies' blocks
 * as their levels', cut by the near plane alone those of its distance
 */
export function predictStoreRecords(out: Uint8Array, object: StorePredictObject, view: StorePredictView) {
  const { count: n, spheres, reaches, levels, rows, ranges, mapped, stageReaches, self, isCompanion } = object;
  const { raster, spread } = view;
  const [bandMin, bandMax] = view.band;
  const hasLevels = object.levelCount > 0;
  const hasWants = hasLevels && !isCompanion;
  // reached and not of these flags: wanted
  const settled = object.keepsWants ? StageAnchor : StageAnchor | StageMade;
  const ghost = object.ghostBlock >= 0 && !isCompanion ? object.ghostBlock * n : -1;
  const isBeside = isCompanion && object.hasRaster;
  const stageEnd = isCompanion ? 1 : levels;
  const rowMembers = rows?.members;
  const rowStages = rows?.stages;
  const rowCount = rowMembers ? rowMembers.length / PagedMemberRowWords : 0;
  // as the kernel tests them: moved by the transient transform
  const t = view.objectTransform;
  const objectScale = Mat4.getMaxScaleOnAxis(t);
  const scale = object.maxScale * objectScale * 1.001;
  // over the instances' spread (`LodView.spread`: the kernel's level by an instance's distance times its factor), as
  // `mayReachLevel`
  const most = getLevelSpreadMost(spread);
  const least = getLevelSpreadLeast(spread);
  for (let i = 0; i < 6; ++i) {
    const { normal, constant } = view.frustum[i as 0];
    planes[i * 4] = normal[0];
    planes[i * 4 + 1] = normal[1];
    planes[i * 4 + 2] = normal[2];
    planes[i * 4 + 3] = constant;
  }
  const [cx, cy, cz] = view.cameraPlane.normal;
  const cw = view.cameraPlane.constant;
  const cut = object.cutBlock;
  // the near plane's distance from the camera's (the frustum's last), every distance where they are not parallel (the
  // levels' frozen)
  const isParallel = cx * planes[20] + cy * planes[21] + cz * planes[22] > 1 - 1e-6;
  const near = object.isClipped || !isParallel ? Infinity : cw - planes[23];
  for (let s = 0; s < n; ++s) {
    const o = s * 4;
    const radius = spheres[o + 3];
    if (!(radius >= 0)) continue;
    const r = getPredictedRadius(radius, reaches[s] ?? 0, stageReaches[s] ?? 0, object.maxScale) * objectScale;
    const sx = spheres[o];
    const sy = spheres[o + 1];
    const sz = spheres[o + 2];
    const x = t[0] * sx + t[4] * sy + t[8] * sz + t[12];
    const y = t[1] * sx + t[5] * sy + t[9] * sz + t[13];
    const z = t[2] * sx + t[6] * sy + t[10] * sz + t[14];

    let inside = true;
    for (let i = 0; i < 24 && inside; i += 4) {
      inside = planes[i] * x + planes[i + 1] * y + planes[i + 2] * z + planes[i + 3] >= -r;
    }
    if (!inside) continue;
    const d = cx * x + cy * y + cz * z + cw;
    const nearest = d - r;
    // wholly before or past the object's range: its draws drop every fragment there
    if (d + r < bandMin || nearest > bandMax) continue;
    const reachMost = (d + r) * most;
    const reachLeast = nearest * least;

    const hasRow = s < rowCount;
    const stageCount = hasRow ? rowMembers![s * PagedMemberRowWords + MemberInfo] & MemberCountMask : 0;
    const firstRow = hasRow ? rowMembers![s * PagedMemberRowWords + MemberFirst] : 0;
    if (ghost >= 0) {
      // its last stage's copies in the second block, the others in the first (and where it has no stages)
      out[ghost + s] = 1;
      const count = hasLevels ? stageCount : 0;
      const at = (s * levels + count - 1) * 2;
      if (count === 0 || !(reachMost < (ranges[at] ?? 0) || reachLeast > (ranges[at + 1] ?? Infinity))) {
        out[ghost + n + s] = 1;
      }
    }
    // (a member of no stages has the row of one, its anchor)
    const ownRows = Math.max(1, stageCount);
    // a companion's of its object's finest stage alone, the others' empty
    for (let j = 0; j < stageEnd; ++j) {
      const at = (s * levels + j) * 2;
      // its row's words; a stage past the member's last its last's object, no flags of its own
      const row = firstRow + Math.min(j, ownRows - 1);
      const w = row * PagedStageRowWords;
      const flags = hasRow && j < ownRows ? (rowStages![w + StageFlags] ?? 0) : 0;
      // its stage wanted where its instances may be at it, not where it is drawn for another (`StageMaking`)
      if (hasWants && (flags & settled) === 0) {
        if (!(reachMost < (mapped[at] ?? 0) || reachLeast > (mapped[at + 1] ?? Infinity))) {
          object.want(s, j, Math.max(0, nearest));
        }
      }
      // its region's distances: its ranges, and those of the stages it is drawn for (`StoreStageRows.ranges`)
      const lo = ranges[at] ?? 0;
      if (hasLevels && (reachMost < lo || reachLeast > (ranges[at + 1] ?? Infinity))) continue;
      // another object's stage: its record there draws it
      if (hasRow && (rowStages![w + StageObject] ?? 0) !== self) continue;
      const isClassed = flags !== 0 && getStageClass(rowStages!, row) >= 0;
      if (cut >= 0 && !isClassed) {
        // (their nearest points at most twice their reach behind it)
        const reach = Math.max(reaches[s] ?? 0, stageReaches[s] ?? 0) * scale;
        if (nearest <= near && (!hasLevels || lo <= (near + 2 * reach) * most)) out[(cut + j) * n + s] = 1;
      }
      const rasterRecord = (levels + j) * n + s;
      // a companion's: its object's copies there whatever draws them
      if (isBeside) out[rasterRecord] = 1;
      if (raster) {
        out[rasterRecord] = 1;
        // its instances' nearest distance at the level, their largest sphere
        const from = Math.max(nearest, hasLevels ? lo / most : -Infinity);
        const largest = (object.rasterRows[o + Math.min(j, 3)] ?? 0) * scale;
        // the near test by the raster's plane (the camera's own where the levels' is frozen)
        const pl = raster.plane;
        const own = (pl ? pl.normal[0] * x + pl.normal[1] * y + pl.normal[2] * z + pl.constant : d) - r;
        if (largest > 0 && own - largest > raster.near && isRasterSize(raster, largest, from)) continue;
      }
      // drawn by its object's class draw: its own record none, its raster's as any (the kernel's raster regions not
      // classed)
      if (isClassed) continue;
      out[j * n + s] = 1;
    }
  }
}

/** Whether `a` and `b` hold the same bytes; both from their buffers' starts. By words: a store's of 100 KB an object */
export function isSameBytes(a: Uint8Array, b: Uint8Array) {
  if (a.length !== b.length) return false;
  const words = a.length >> 2;
  const wa = new Uint32Array(a.buffer, 0, words);
  const wb = new Uint32Array(b.buffer, 0, words);
  for (let i = 0; i < words; ++i) if (wa[i] !== wb[i]) return false;
  for (let i = words * 4; i < a.length; ++i) if (a[i] !== b[i]) return false;
  return true;
}
