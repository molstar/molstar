/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { LodLevelsValue, LodView } from '../renderable.js';
import { LodFadeBys, LodFadeModes } from '../lod-pixels.js';
import {
  getDrawnStage,
  MemberCountMask,
  MemberFirst,
  MemberInfo,
  MemberNearest,
  PagedMemberRowWords,
  type PagedStageRows,
  PagedStageRowWords,
  setMemberOffset,
  setMemberRow,
  setStageRow,
  getStageFadeBits,
  getStageFadeSteps,
  StageFadeMask,
  StageAnchor,
  StageClassMask,
  StageClassShift,
  StageFlags,
  StageMade,
  StageStandIn,
} from '../compute/paged-stages.js';

// A page store's stage rows from its objects' members (`paged-stages.ts`, `particle-store.md` §2): a member's levels'
// ranges for a view; a stage a level of the member's (its index the draws' list); the most stages of any member the
// regions' a member.

/** What the rows read of a store's object (`SharePart`) */
export interface StageRowsPart {
  /** by member its reach, below 0 where the member is not this object's (a member may be of several: its stages') */
  readonly reaches: ArrayLike<number>;
  /** by member its bounding sphere's center from its particle, three each (`MemberOffset`); none: at it */
  readonly offsets?: ArrayLike<number>;
  /** member `m`'s levels as its object draws them */
  readonly levelsOf: (m: number) => LodLevelsValue | undefined;
  /**
   * member `m`'s largest sphere (its padding, in its reach) at scale 1: a stage's its scale times it (its corrected
   * reach, `getStageReach`); 0 none
   */
  readonly largestOf: (m: number) => number;
  /** its last dispatch of a view with the raster asked for its split */
  readonly raster: boolean;
  /** its geometry of stage `j` of member `m` made (`StageMaking`): whether it is made now; none: always */
  readonly make?: (m: number, j: number) => boolean;
  /** its geometry of stage `j` of member `m` freed (a let-go); none: never let go (nothing to free) */
  readonly free?: (m: number, j: number) => void;
  /**
   * the sizes of the classes its stages are drawn by, ascending, at most `StoreClasses` (a surface's its triangles'
   * vertices, items' their items, `classCountOf`): a stage of at most a class's size that class's in its row
   * (`StageClassShift`, the first that holds it); none or empty: none (`particle-store.md` §2)
   */
  readonly classSizes?: readonly number[];
  /**
   * what a stage is classed by where not its draw count (`count`): items' (spheres', tubes') the items it draws at the
   * level, the sizes' units
   */
  readonly classCountOf?: (m: number, j: number, count: number) => number;
}

/** the class of a stage of `count` (indices or vertices) among `sizes` (ascending): the first holding it, -1 none */
export function getStageClassOf(count: number, sizes: readonly number[] | undefined) {
  if (!sizes || count <= 0) return -1;
  for (let c = 0; c < sizes.length; ++c) if (count <= sizes[c]) return c;
  return -1;
}

/** Far beyond any distance: a by-ranges stage not drawn in an orthographic view (after the one that is) */
const Far = 1e30;

/**
 * A stage's near end (`StageNear`, a distance): its range's least as `LodView.getRange`'s without its fade
 * band (the store has no dither: an instance in a band its finer stage's, as the first range holding it was); an
 * orthographic view's (one level for the view) 0 for the level of its pixel size, a stage before it below any distance
 * and one after past any
 */
export function getRangeNear(levels: LodLevelsValue, j: number, lod: LodView) {
  const [min, max] = levels[j];
  if (!((levels.pixelSize ?? 0) > 0)) return min;
  if (lod.depthScale > 0) return min / lod.depthScale;
  const y = lod.pixelSize;
  return min <= y ? (y < max ? 0 : -Far) : Far;
}

export interface StoreStageRows extends PagedStageRows {
  /**
   * per member and stage (`member * stages + stage`, a region) the distances its instances may be drawn in its region
   * at (two floats: least and end; a stage's own and those of the stages it is drawn for, `getDrawnStage`), by `lod`,
   * without the spread: the records predicted (`mayReachLevel`)
   */
  readonly ranges: Float32Array;
  /** per member and stage the distances its instances are at it, made or not: the stages wanted (`StageMaking`) */
  readonly mapped: Float32Array;
  /** per member its stages' largest corrected reach (`getStageReach`), its reach where it has none: the records predicted */
  readonly reaches: Float32Array;
}

/**
 * A stage's corrected reach (`levels-of-detail.md` §8): the member's `reach` (to its largest sphere's far side, the
 * sphere `padding` at scale 1) with that sphere at the stage's `scale`, never less than the reach. Why: a coarse stage's
 * larger spheres reach past the member's own; the frustum and the clips by the member's reach cut them off at a view's
 * edge. The level is picked by the member's bounding sphere (`MemberOffset`; the stage follows from the level)
 */
export function getStageReach(reach: number, padding: number, scale: number) {
  return reach + padding * Math.max(0, Math.abs(scale) - 1);
}

/**
 * A member's sphere for the records predicted (`predictRecords`): its `radius` (its box's half diagonal and its `reach`)
 * with the reach replaced by the larger of it and its stages' largest corrected reach (`stageReach`), times the
 * instances' largest scale (`maxScale`, at least 1: the box's reach at scale 1 covers a smaller one), as the kernel's
 * frustum tests an instance by its own reach or its stage's times its scale
 */
export function getPredictedRadius(radius: number, reach: number, stageReach: number, maxScale: number) {
  return radius - reach + Math.max(reach, stageReach) * Math.max(1, maxScale);
}

/**
 * The stage rows of a store's `memberCount` members of `parts` (a member its first part's whose reach is not below 0:
 * its levels' boundaries the stages'), at most `stages` a member (the regions'), for `lod`; a stage's row its object's (`getStageObject`: its geometry, scale, reach and largest sphere that part's)
 */
export function getStoreStageRows(
  parts: readonly StageRowsPart[],
  memberCount: number,
  stages: number,
  lod: LodView,
  /** whether stage `j` of member `m` is made (`StageMaking.isMade`; none: every stage); its anchor always */
  made?: (m: number, j: number) => boolean,
): StoreStageRows {
  const n = Math.max(1, memberCount);
  const s = Math.max(1, stages);
  const members = new Uint32Array(n * PagedMemberRowWords);
  const rows = new Uint32Array(n * s * PagedStageRowWords);
  const ranges = new Float32Array(n * s * 2);
  const mapped = new Float32Array(n * s * 2);
  // a stage past a member's last at no distance: neither predicted nor wanted
  for (let i = 0; i < n * s; ++i) {
    ranges[i * 2] = mapped[i * 2] = Infinity;
    ranges[i * 2 + 1] = mapped[i * 2 + 1] = -Infinity;
  }
  const reaches = new Float32Array(n);
  const stageRow = { object: 0, first: 0, count: 0, scale: 1, reach: 0, largest: 0, flags: 0 };
  // a part's classes read once, not once a stage: its getter may go over its members (a surface's limit by its
  // object's levels)
  const classSizes = parts.map((p) => p.classSizes);
  for (let m = 0; m < memberCount; ++m) {
    let object = -1;
    for (let p = 0; p < parts.length && object < 0; ++p) if (parts[p].reaches[m] >= 0) object = p;
    if (object < 0) continue;
    const part = parts[object];
    const levels = part.levelsOf(m);
    const count = Math.min(levels?.length ?? 0, s);
    setMemberRow(members, m, m * s, count, levels?.ranges ? MemberNearest : 0);
    const { offsets } = part;
    if (offsets) {
      setMemberOffset(members, m, offsets[m * 3], offsets[m * 3 + 1], offsets[m * 3 + 2], part.reaches[m]);
    }
    reaches[m] = part.reaches[m];
    // a member of no levels its stage 0's row all the same (its reach, its largest sphere: the raster's test)
    for (let j = 0; j < Math.max(1, count); ++j) {
      // the stage's object: the first of the member's whose levels draw something at it, else the member's own
      const by = count > 0 ? getStageObject(parts, m, j, object) : object;
      const at = parts[by];
      const l = count > 0 ? (at.levelsOf(m)?.[j] ?? levels![j]) : undefined;
      const padding = at.largestOf(m);
      stageRow.object = by;
      stageRow.first = l?.[5] ?? 0;
      stageRow.count = l?.[2] ?? 0;
      stageRow.scale = l?.[3] ?? 1;
      stageRow.reach = getStageReach(at.reaches[m], padding, l?.[3] ?? 1);
      reaches[m] = Math.max(reaches[m], stageRow.reach);
      stageRow.largest = (at.raster ? padding : 0) * (l?.[3] ?? 1);
      // the coarsest the anchor (always made, `levels-of-detail.md` §1); the others made where wanted; every stage
      // standing in for a finer one as yet
      const anchor = j === Math.max(1, count) - 1;
      const isMade = anchor || !made || made(m, j);
      stageRow.flags =
        (isMade ? StageMade : 0) |
        StageStandIn |
        (anchor ? StageAnchor : 0) |
        getStageFadeBits(
          getStageShare(parts, object, levels, m, j, lod),
          getFadeModeCode(at.levelsOf(m) ?? levels),
          getStageByCode(parts, object, levels, m, j),
        );
      // a stage by its class (`particle-store.md` §2), its object's
      const c = l ? getStageClassOf(at.classCountOf?.(m, j, stageRow.count) ?? stageRow.count, classSizes[by]) : -1;
      if (c >= 0) stageRow.flags |= ((c + 1) & StageClassMask) << StageClassShift;
      setStageRow(rows, m * s + j, stageRow, l ? getRangeNear(levels!, j, lod) : 0);
    }
    setStageRanges(mapped, m * s, levels, count, lod, (j) => getStageShare(parts, object, levels, m, j, lod));
    setDrawnRanges(ranges, mapped, members, rows, m, m * s, count);
  }
  return { members, stages: rows, ranges, mapped, reaches };
}

/**
 * member `m`'s regions' ranges from `o` (`StoreStageRows.ranges`): a stage's distances its drawn stage's
 * (`getDrawnStage`: itself where made, else the one that stands in). Why: a copy at a stage not made is drawn in another
 * stage's region; predicted by its own stage's distances alone, that region's record was not, and the copy not drawn
 */
function setDrawnRanges(
  out: Float32Array,
  mapped: Float32Array,
  members: Uint32Array,
  rows: Uint32Array,
  m: number,
  o: number,
  count: number,
) {
  if (count === 0) {
    out[o * 2] = mapped[o * 2];
    out[o * 2 + 1] = mapped[o * 2 + 1];
    return;
  }
  for (let j = 0; j < count; ++j) {
    out[(o + j) * 2] = Infinity;
    out[(o + j) * 2 + 1] = -Infinity;
  }
  for (let j = 0; j < count; ++j) {
    const d = getDrawnStage(members, rows, m, j);
    if (d >= count) continue;
    out[(o + d) * 2] = Math.min(out[(o + d) * 2], mapped[(o + j) * 2]);
    out[(o + d) * 2 + 1] = Math.max(out[(o + d) * 2 + 1], mapped[(o + j) * 2 + 1]);
  }
}

/**
 * `rows`' stages made again by `made` (the anchor's always), in place, and the regions' ranges with them (a stage's
 * drawn stage another); whether a stage's flag changed. Why in place: a make or a let-go changes flags alone, not a
 * member's ranges, objects or reaches
 */
export function setStageRowsMade(rows: StoreStageRows, made: (m: number, j: number) => boolean) {
  const { members, stages } = rows;
  const memberCount = members.length / PagedMemberRowWords;
  const s = memberCount > 0 ? stages.length / PagedStageRowWords / memberCount : 0;
  let changed = false;
  for (let m = 0; m < memberCount; ++m) {
    const count = members[m * PagedMemberRowWords + MemberInfo] & MemberCountMask;
    const first = members[m * PagedMemberRowWords + MemberFirst];
    let member = false;
    for (let j = 0; j + 1 < count; ++j) {
      const w = (first + j) * PagedStageRowWords + StageFlags;
      const flags = made(m, j) ? stages[w] | StageMade : stages[w] & ~StageMade;
      if (flags === stages[w]) continue;
      stages[w] = flags;
      member = true;
    }
    if (!member) continue;
    changed = true;
    setDrawnRanges(rows.ranges as Float32Array, rows.mapped, members, stages, m, m * s, count);
  }
  return changed;
}

/** a page store's stages' times (ms), a module value: a stage not wanted for `letGoCooldownMs` let go */
export const PagedStageTimes = { letGoCooldownMs: 1000 } as const;

/**
 * A page store's stages made by wants (`levels-of-detail.md` §1): a stage made where its instances may be at it (the
 * records predicted, `want`), the nearest first; let go once not wanted for the cooldown (`PagedStageTimes`); a
 * member's anchor (its coarsest) made whatever this says (`getStoreStageRows`). A stage another object makes (its
 * geometry, `make` false while it is made) is drawn by its stand-in until made
 */
export interface StageMaking {
  /** advanced where a stage was made or let go */
  readonly version: number;
  /** stage `j` of member `m` wanted: its instances may be at it, the nearest at `distance` */
  want(m: number, j: number, distance: number): void;
  isMade(m: number, j: number): boolean;
  /**
   * at `time`: the stages wanted since the last made, the nearest first (`make`: whether its object has it now; none:
   * made), and the made ones wanted no more for the cooldown let go where `letGo` lets them (none: all); whether any
   * was. `letGo` false: none let go, the cooldown of each begun anew once some may be (their wants may not be told)
   */
  update(
    time: number,
    make?: (m: number, j: number) => boolean,
    letGo?: false | ((m: number, j: number) => boolean),
  ): boolean;
}

/** a stage's key: its member's, then its index (at most `MaxMemberStages`, under 16) */
const stageKey = (m: number, j: number) => m * 16 + j;

export function createStageMaking(): StageMaking {
  const made = new Set<number>();
  /** `made` by key: asked as the rows are written, and by a prediction's wants */
  let madeFlags = new Uint8Array(1024);
  const wantedAt = new Map<number, number>();
  /** the wants since the last update: by key the nearest distance */
  const wants = new Map<number, number>();
  const order: number[] = [];
  /** the last update let none go */
  let kept = false;
  let version = 0;
  return {
    get version() {
      return version;
    },
    want(m, j, distance) {
      const k = stageKey(m, j);
      const d = wants.get(k);
      if (d === undefined || distance < d) wants.set(k, distance);
    },
    isMade: (m, j) => madeFlags[stageKey(m, j)] === 1,
    update(time, make, letGo) {
      let changed = false;
      order.length = 0;
      for (const k of wants.keys()) {
        wantedAt.set(k, time);
        if (!made.has(k)) order.push(k);
      }
      order.sort((a, b) => wants.get(a)! - wants.get(b)!);
      for (const k of order) {
        if (make && !make(Math.floor(k / 16), k % 16)) continue;
        made.add(k);
        if (k >= madeFlags.length) {
          const flags = new Uint8Array(Math.max(k + 1, madeFlags.length * 2));
          flags.set(madeFlags);
          madeFlags = flags;
        }
        madeFlags[k] = 1;
        changed = true;
      }
      wants.clear();
      if (kept && letGo !== false) for (const k of made) wantedAt.set(k, time);
      kept = letGo === false;
      for (const k of kept ? [] : made) {
        if (time - (wantedAt.get(k) ?? Number.NEGATIVE_INFINITY) <= PagedStageTimes.letGoCooldownMs) continue;
        if (letGo && !letGo(Math.floor(k / 16), k % 16)) continue;
        made.delete(k);
        madeFlags[k] = 0;
        wantedAt.delete(k);
        changed = true;
      }
      if (changed) version += 1;
      return changed;
    },
  };
}

/**
 * The object (a part's index) that draws stage `j` of member `m` (`particle-store.md` §2): the first part of the member
 * (its reach not below 0) whose levels draw something at it, else `own` (the member's: its levels' boundaries the
 * stages'). Why the first: a copy's pick writes it into one region, and one object's record draws it there
 */
export function getStageObject(parts: readonly StageRowsPart[], m: number, j: number, own: number) {
  for (let p = 0; p < parts.length; ++p) {
    if (!(parts[p].reaches[m] >= 0)) continue;
    if ((parts[p].levelsOf(m)?.[j]?.[2] ?? 0) > 0) return p;
  }
  return own;
}

/**
 * the band share before member `m`'s stage `j` (`StageFadeShift`), set by whoever set up the ranges: within one object
 * its levels' own (`LodLevelsValue.fade`); where the stage before is another object's, the larger of the two objects'
 * overlaps (`LodLevelsValue.overlap`, else their `fade`); none for the first
 */
function getStageFade(
  parts: readonly StageRowsPart[],
  own: number,
  levels: LodLevelsValue | undefined,
  m: number,
  j: number,
) {
  if (j === 0) return 0;
  const by = getStageObject(parts, m, j, own);
  const before = getStageObject(parts, m, j - 1, own);
  const at = parts[by].levelsOf(m) ?? levels;
  if (by === before) return at?.fade ?? 0;
  const from = parts[before].levelsOf(m) ?? levels;
  return Math.max(at?.overlap ?? at?.fade ?? 0, from?.overlap ?? from?.fade ?? 0);
}

/**
 * the band share before member `m`'s stage `j` as the cull reads it (`getStageFadeSteps`'), the CPU's ranges the GPU's:
 * at most the share that starts the band at the stage before's near end, so that no distance is in a band of two
 * boundaries (a copy in one band at a time, from its start: `pickStage` tests the next boundary alone)
 */
function getStageShare(
  parts: readonly StageRowsPart[],
  own: number,
  levels: LodLevelsValue | undefined,
  m: number,
  j: number,
  lod: LodView,
) {
  const fade = getStageFade(parts, own, levels, m, j);
  if (fade <= 0 || !levels) return 0;
  const near = getRangeNear(levels, j, lod);
  // a stage that ends where it starts has none, the one after it its own from the stage before both (`stageAfter`)
  if (j + 1 < levels.length && near > 0 && getRangeNear(levels, j + 1, lod) <= near) return 0;
  let b = j - 1;
  while (b > 0 && getRangeNear(levels, b, lod) >= near) b -= 1;
  const before = getRangeNear(levels, b, lod);
  // no band where the stage before starts at this one's start or after (it would reach past that boundary)
  const limit = near > 0 && near < Far && before > 0 ? Math.max(0, 1 - before / near) : 1;
  return getStageFadeSteps(fade, limit) / StageFadeMask;
}

/**
 * the code of where the band before member `m`'s stage `j` is taken (`LodFadeBys`, `StageByShift`): its object's,
 * across two objects the larger of theirs (each part's where either takes it there: both sides by one share)
 */
function getStageByCode(
  parts: readonly StageRowsPart[],
  own: number,
  levels: LodLevelsValue | undefined,
  m: number,
  j: number,
) {
  if (j === 0) return 0;
  const code = (l: LodLevelsValue | undefined) => Math.max(0, LodFadeBys.indexOf(l?.fadeBy ?? 'instance'));
  const by = getStageObject(parts, m, j, own);
  const before = getStageObject(parts, m, j - 1, own);
  return Math.max(code(parts[by].levelsOf(m) ?? levels), code(parts[before].levelsOf(m) ?? levels));
}

/** the code of a stage's object's fade mode (`LodFadeModes`, `StageModeShift`) */
function getFadeModeCode(levels: LodLevelsValue | undefined) {
  return Math.max(0, LodFadeModes.indexOf(levels?.fadeMode ?? 'dither'));
}

/** a member's stages' distance ranges (`StoreStageRows.ranges`) from `o`: by its levels' ranges */
function setStageRanges(
  out: Float32Array,
  o: number,
  levels: LodLevelsValue | undefined,
  count: number,
  lod: LodView,
  /** stage j's band share: its region drawn from that share before its near end too */
  fadeOf: (j: number) => number = () => 0,
) {
  if (count === 0) {
    out[o * 2] = 0;
    out[o * 2 + 1] = Infinity;
    return;
  }
  for (let j = 0; j < count; ++j) {
    out[(o + j) * 2] = Infinity;
    out[(o + j) * 2 + 1] = -Infinity;
  }
  for (let j = 0; j < count; ++j) {
    const near = getRangeNear(levels!, j, lod);
    const lo = near > 0 && near < Far ? near * (1 - fadeOf(j)) : near;
    const hi = j + 1 < count ? getRangeNear(levels!, j + 1, lod) : Infinity;
    out[(o + j) * 2] = lo;
    out[(o + j) * 2 + 1] = Math.max(lo, hi);
  }
}

/**
 * Whether rows written by a view's scale `a` (`LodView.depthScale` or `pixelSize`) hold at `b`: the same but for its
 * last digits. Why: a perspective view's scale comes from its projection, whose rounding differs as the camera moves,
 * and all rows would be written again for it each frame. 0 (the other projection's) only as itself. `a` is the scale
 * the rows were written by, not the last frame's: a slow change adds up
 */
export function isSameRowScale(a: number, b: number) {
  return a === b || (a > 0 && b > 0 && Math.abs(a - b) <= 1e-6 * a);
}
