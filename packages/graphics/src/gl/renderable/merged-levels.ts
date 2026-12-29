/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ValueCell } from '@molstar/core/util';
import type { Vec3 } from '@molstar/core/math/linear-algebra';
import { hasInstanceCells } from '../transform-parts.js';
import { getGhostLevels, type LodLevelsValue } from '../renderable.js';
import { SegmentTexels } from './schema.js';
import { conformLodLevels, type MergeableValues, type MergeRecord } from './merge-key.js';
import { getDataVertexCount, getIsoTableBase, type MemberCells } from './merged-member-cells.js';
import type { MergedInstanceSource, MergedSegments } from './merged.js';

/** the levels a member has at most (`cullRows`): those a cull has (`MaxCullLevels`) and more */
const MaxCullRowLevels = 16;

/** What a merged object's levels of detail (`createMergedLevels`) read of it */
export interface MergedLevelsHost {
  readonly shared: MergeableValues;
  readonly members: readonly MergeRecord[];
  readonly memberCells: readonly MemberCells[];
  readonly hasElements: boolean;
  readonly source: MergedInstanceSource | undefined;
}

/**
 * A merged object's members' levels of detail as its buffers hold them (`Merged.lodLevels`), the member whose levels
 * are the object's (`Merged.levelsMember`) and the levels it is culled and drawn by (`Merged.cullLevels`)
 */
export function createMergedLevels(host: MergedLevelsHost) {
  const { shared, members, memberCells, hasElements, source } = host;
  const n = members.length;
  // levels that are ranges of a member's indices: as packed (`Merged.lodLevels`), cells of their own
  const rangeLevels = hasElements && !!shared.lodLevels;
  const lodLevels = members.map((v) => {
    const cell = v.lodLevels as ValueCell<LodLevelsValue> | undefined;
    return rangeLevels && cell ? ValueCell.create(cell.ref.value) : cell;
  });
  /**
   * member i's levels as its cell holds them, into `lodLevels` (with its indices packed): called where the member's
   * cell advanced, so the object's advances too, also for counts written in place (a level turned on or off as it is
   * made on demand: the same array), which a culler's layout goes by
   */
  function updateLevels(i: number) {
    const cell = lodLevels[i];
    const value = memberCells[i].lodLevels?.ref.value as LodLevelsValue | undefined;
    if (rangeLevels && cell && value) ValueCell.update(cell, value);
    if (rangeLevels) levelsMember = -1;
  }
  /**
   * `Merged.levelsMember`, -1 where a member's levels changed since it was found (a source's: found once a `sync`, which
   * alone takes its members over; read tens of times a frame, a pass over every member: milliseconds of thousands)
   */
  let levelsMember = -1;
  function getLevelsMember() {
    if (levelsMember >= 0) return levelsMember;
    levelsMember = 0;
    const levelsOf = (i: number) => lodLevels[i]?.ref.value as LodLevelsValue | undefined;
    for (let i = 0, most = levelsOf(0)?.length ?? 0; i < n && (source || rangeLevels); ++i) {
      const l = levelsOf(i);
      if (source ? (l?.length ?? 0) > most : l?.ranges) [levelsMember, most] = [i, l!.length];
      if (!source && l?.ranges) break;
    }
    return levelsMember;
  }
  /**
   * per member its levels as the object's levels to cull by were made of (`findCullLevels`): its cell's version, as
   * many as it has (0: none that count) and each one's start, end and count. Why numbers in an array: a member's levels
   * change as one is made or let go, and all are gone through again for it (thousands: milliseconds over the values)
   */
  const cullRows = { versions: new Float64Array(0), lengths: new Uint8Array(0), rows: new Float64Array(0), own: false };
  let lastCullLevels: ValueCell<LodLevelsValue> | undefined;
  /** the rows of the members whose levels changed read again; whether any did */
  function readCullRows(own: boolean) {
    const r = cullRows;
    if (r.versions.length !== n || r.own !== own) {
      r.versions = new Float64Array(n).fill(NaN);
      r.lengths = new Uint8Array(n);
      r.rows = new Float64Array(n * MaxCullRowLevels * 3);
      r.own = own;
    }
    let changed = false;
    for (let i = 0; i < n; ++i) {
      const cell = lodLevels[i];
      const version = cell ? cell.ref.version : -1;
      if (r.versions[i] === version) continue;
      r.versions[i] = version;
      changed = true;
      const v = cell?.ref.value as LodLevelsValue | undefined;
      const length = v && (v.pixelSize ?? 0) > 0 && !!v.ranges === own ? Math.min(v.length, MaxCullRowLevels) : 0;
      r.lengths[i] = length;
      for (let j = 0, o = i * MaxCullRowLevels * 3; j < length; ++j, o += 3) {
        r.rows[o] = v![j][0];
        r.rows[o + 1] = v![j][1];
        r.rows[o + 2] = v![j][2];
      }
    }
    return changed;
  }
  let cullLevels: ValueCell<LodLevelsValue> | undefined;
  /**
   * `Merged.cullLevels`: the levels the object is culled and drawn by. Items drawn as quads by size on screen whose
   * members' ranges differ: each level from the members' earliest start to their latest end, a member's own ranges
   * the vertex stage's (its starts in the segment data, `writeSegmentLod`): members of other sizes or layouts merge,
   * each level starting at its own distance. Otherwise the levels member's (`getLevelsMember`)
   */
  function getCullLevels(): ValueCell<LodLevelsValue> | undefined {
    if (source) return findCullLevels();
    if (!cullLevelsFound) {
      foundCullLevels = findCullLevels();
      cullLevelsFound = true;
    }
    return foundCullLevels;
  }
  /**
   * the cell `getCullLevels` found since the last `sync`, which alone takes the members' levels over: read several
   * times a frame, found by a pass over every member (thousands of targets: milliseconds a frame)
   */
  let foundCullLevels: ValueCell<LodLevelsValue> | undefined;
  let cullLevelsFound = false;
  function findCullLevels(): ValueCell<LodLevelsValue> | undefined {
    const member = lodLevels[getLevelsMember()] as ValueCell<LodLevelsValue> | undefined;
    // ranges of members' indices: the levels member's, but where each member's starts are its own
    // (`LodLevelsValue.own`), all members' together as quads'
    // (also for members culled by instance, surfaces: a target's levels end at its own far start, `createMergedValues`)
    const ownRanges = !!member?.ref.value?.own && (rangeLevels || !!member.ref.value.ranges);
    if ((rangeLevels && !ownRanges) || source || n < 2) return member;
    // counts written in place as a member's level is made (`setSurfaceLevelDrawn`) advance its cell too
    if (!readCullRows(ownRanges)) return lastCullLevels;
    const { lengths, rows } = cullRows;
    const stride = MaxCullRowLevels * 3;
    let differ = false;
    let mostAt = -1;
    for (let i = 0; i < n; ++i) {
      const length = lengths[i];
      if (length === 0) continue;
      if (mostAt < 0 || length > lengths[mostAt]) {
        mostAt = i;
        continue;
      }
      if (differ) continue;
      if (length !== lengths[mostAt]) differ = true;
      for (let j = 0, o = i * stride, q = mostAt * stride; j < length && !differ; ++j, o += 3, q += 3) {
        if (rows[o] !== rows[q] || rows[o + 1] !== rows[q + 1]) differ = true;
      }
    }
    if (!differ || mostAt < 0) return (lastCullLevels = member);
    const most = lodLevels[mostAt]!.ref.value as LodLevelsValue;
    // a member after the other, in the rows' order: a level after the other reads all of them from memory each time
    const all = new Float64Array(stride);
    for (let o = 0; o < stride; o += 3) all[o] = Infinity;
    for (let i = 0; i < n; ++i) {
      for (let o = 0, q = i * stride, ol = lengths[i] * 3; o < ol; o += 3, q += 3) {
        if (rows[q] < all[o]) all[o] = rows[q];
        if (rows[q + 1] > all[o + 1]) all[o + 1] = rows[q + 1];
        if (rows[q + 2] > all[o + 2]) all[o + 2] = rows[q + 2];
      }
    }
    const value = most.map((l, j) => {
      const level = l.slice() as unknown as LodLevelsValue[0];
      const min = j < MaxCullRowLevels ? all[j * 3] : Infinity;
      const max = j < MaxCullRowLevels ? all[j * 3 + 1] : 0;
      const count = j < MaxCullRowLevels ? all[j * 3 + 2] : 0;
      if (min !== Infinity) (level as unknown as number[])[0] = min;
      if (max !== 0) (level as unknown as number[])[1] = max;
      // a level drawn where any member draws it (each member by its own count in the vertex stage)
      if (ownRanges) (level as unknown as number[])[2] = count;
      return level;
    }) as unknown as LodLevelsValue;
    // the levels' other properties (pixel size, radius, chain) the most levels member's
    for (const k of Object.keys(most)) {
      if (!/^\d+$/.test(k))
        (value as unknown as Record<string, unknown>)[k] = (most as unknown as Record<string, unknown>)[k];
    }
    const old = cullLevels?.ref.value;
    // the same levels as before: not advanced (what culls by them reads its cell's version)
    if (old && old.length === value.length && value.every((l, j) => l.every((x, k) => x === old[j][k])))
      return (lastCullLevels = cullLevels);
    if (cullLevels) ValueCell.update(cullLevels, value);
    else cullLevels = ValueCell.create(value);
    return (lastCullLevels = cullLevels);
  }
  /** the object's levels where they are ranges of members' indices (`getLevelsMember`'s), undefined otherwise or a source's */
  function getObjectRanges() {
    if (!rangeLevels || source) return undefined;
    const to = lodLevels[getLevelsMember()]?.ref.value as LodLevelsValue | undefined;
    return to?.ranges ? to : undefined;
  }

  return {
    lodLevels,
    updateLevels,
    getLevelsMember,
    getCullLevels,
    getObjectRanges,
    /** the cell `getCullLevels` found let go, and a source's levels member: found again at the next call (`sync`) */
    clearFound() {
      if (source) levelsMember = -1;
      cullLevelsFound = false;
    },
  };
}

/** What a merged object's segment data's levels (`createSegmentLodWriter`) read of it */
export interface SegmentLodHost {
  readonly members: readonly MergeRecord[];
  readonly source: MergedInstanceSource | undefined;
  readonly segments: MergedSegments;
  getObjectRanges(): LodLevelsValue | undefined;
  readonly sizeTableBases: readonly number[];
  readonly siteColorTableBases: readonly number[];
  readonly vertexInstanceOffsets: readonly number[];
  readonly isoVertexBases: readonly number[];
  /** the indices of an item of its counted pattern (items drawn by class: their count and first, 0 none) */
  readonly itemIndices?: number;
}

/** The writer of a member's levels and sites into the segment data (`tSegment`) */
export function createSegmentLodWriter(host: SegmentLodHost) {
  const { members, source, segments, getObjectRanges } = host;
  const { sizeTableBases, siteColorTableBases, vertexInstanceOffsets, isoVertexBases } = host;
  /** member i's group offset in its own segment data, in place of the sites' origin, high and low 16 bits */
  function writeGroupBase(i: number, array: Float32Array) {
    const o = (i * SegmentTexels + 4) * 4;
    array[o] = Math.floor(segments.groupBases[i] / 65536);
    array[o + 1] = segments.groupBases[i] % 65536;
  }

  /**
   * member i's own (sphere-count-dependent) per-level scales and strides, its first item in the merged items, its
   * quantized centers' origin and scale (spheres' `dSites`; elements 1 to 4 of its segment data), its data's offset by
   * vertex (5) and a mesh's per-level offsets along its normals (6): quad `p` of level `j`
   * draws the member's item `p * stride_j` (the impostors' quads)
   */
  function writeSegmentLod(i: number, array: Float32Array) {
    const member = members[i];
    // gridless members are drawn at full (undecimated) detail, see the
    // `hasInstanceCells` branch in renderable.ts's cullSegment - no per-level
    // scale compensation or stride applies then, else spheres would render too large, or items twice. A source's
    // members by their levels whatever their grids (culled by level on the GPU, a CPU cull building their grids): the
    // culler's records count a level's items alike (`layoutRegions`), else a stride over the whole count reads past
    // the member's items
    const gridless = !source && !hasInstanceCells(member);
    // but a mesh's levels (ranges of its indices): their scales what its level's draw is told (flat pieces)
    // as the object's ranges where those are another member's (`getObjectRanges`): the culls' levels are of those
    const memberLevels = member.lodLevels?.ref.value as LodLevelsValue | undefined;
    const to = getObjectRanges();
    const levels = to ? conformLodLevels(memberLevels, to) : memberLevels;
    const drawnLevels = !gridless || levels?.ranges ? levels : undefined;
    const o = (i * SegmentTexels + 1) * 4;
    // levels 0 to 3 in texels 1, 2, 6 and 7, levels 4 to 7 in texels 8 to 11 (`SegmentSchema.tSegment`)
    const high = (i * SegmentTexels + 8) * 4;
    for (let j = 0; j < 8; ++j) {
      const at = j < 4 ? o + j : high + j - 4;
      array[at] = drawnLevels?.[j]?.[3] ?? 1;
      array[at + 4] = drawnLevels?.[j]?.[4] ?? 1;
    }
    // high and low 16 bits: exact as floats
    const first = segments.drawBases[i] / 6;
    array[o + 8] = Math.floor(first / 65536);
    array[o + 9] = first % 65536;
    // the member's first entry of the merged size table (`siteType` sizes: the members' tables packed)
    array[o + 10] = sizeTableBases[i];
    // the member's first texel of the merged table of colors by type (`isSiteColorTable`)
    array[o + 11] = siteColorTableBases[i];
    const origin = (member as { uSiteOrigin?: ValueCell<Vec3> }).uSiteOrigin?.ref.value;
    array[o + 12] = origin?.[0] ?? 0;
    array[o + 13] = origin?.[1] ?? 0;
    array[o + 14] = origin?.[2] ?? 0;
    array[o + 15] = (member as { uSiteScale?: ValueCell<number> }).uSiteScale?.ref.value ?? 1;
    // high and low 16 bits each, exact as floats (the offset may be negative: its high part floored)
    const offset = vertexInstanceOffsets[i];
    const vertexCount = source ? 0 : getDataVertexCount(member);
    array[o + 16] = Math.floor(offset / 65536);
    array[o + 17] = offset - Math.floor(offset / 65536) * 65536;
    array[o + 18] = Math.floor(vertexCount / 65536);
    array[o + 19] = vertexCount % 65536;
    // a mesh's level's offset along its normals (`LodLevelsValue`'s `offset`, the vertex stage's by `uLodLevel`)
    for (let j = 0; j < 8; ++j) array[j < 4 ? o + 20 + j : high + 8 + j - 4] = drawnLevels?.[j]?.[7] ?? 0;
    // the member's own starts of its levels 1 to 3 by size on screen (Å a pixel covers, the vertex stage's by
    // `uLodView`; the object's ranges all members' together, `getCullLevels`), 0 where its levels are the object's:
    // items drawn as quads (spheres, points: levels not ranges), and ranges of each member's own starts
    // (`LodLevelsValue.own`, a target's far level)
    const quads = (member as { uVertexCount?: ValueCell<number> }).uVertexCount !== undefined;
    const ownRanges = !!levels?.ranges && !!levels.own && !source;
    const ownQuads = !levels?.ranges && quads && !(member as { dIsoArena?: ValueCell<boolean> }).dIsoArena;
    if (ownRanges || ownQuads) {
      const own = levels && (levels.pixelSize ?? 0) > 0 && !source ? levels : undefined;
      // past the last level its end: none of spheres' (their last drawn to any distance), a stick's one level's
      const end = own && own.length > 0 ? own[own.length - 1][1] : Infinity;
      for (let j = 1; j <= 7; ++j) array[j <= 3 ? o + 23 + j : high + 12 + j - 4] = own ? (own[j]?.[0] ?? end) : 0;
    } else {
      for (let j = 1; j <= 7; ++j) array[j <= 3 ? o + 23 + j : high + 12 + j - 4] = 0;
    }
    // its clip ghost's levels, as the cullers' records (`getGhostLevels`): 4 bits each
    const ghost = getGhostLevels(drawnLevels);
    array[o + 27] = ghost.near + 16 * ghost.far;
    // its items' count and first by its counted pattern (items drawn by class: a copy's from its first, those past its
    // count not drawn, `segmentClassItems`)
    const per = host.itemIndices ?? 0;
    const items = per > 0 ? Math.ceil(((member.drawCount?.ref.value as number | undefined) ?? 0) / per) : 0;
    // by its element offset, as the cullers' records' first (its draw base none where its indices are local)
    const firstItem = per > 0 ? Math.floor(segments.elementOffsets[i] / 4 / per) : 0;
    const c = (i * SegmentTexels + 12) * 4;
    array[c] = Math.floor(items / 65536);
    array[c + 1] = items % 65536;
    array[c + 2] = Math.floor(firstItem / 65536);
    array[c + 3] = firstItem % 65536;
    // a surface in the vertex arena: its page table's base a level in place of the strides (spheres' and points'; a
    // level a surface of its own, `LodLevelsValue.isoBases`, else its own), read by the list's level
    // (`segmentIsoTableBase`), and its first vertex of the merged data by vertex in place of the first item, high and
    // low 16 bits (`segmentIsoVertexBase`; a page store has no data by vertex), and its group offset in place of the
    // sites' origin, high and low 16 bits (`segmentGroups`)
    if ((member as { dIsoArena?: ValueCell<boolean> }).dIsoArena?.ref.value) {
      const base = getIsoTableBase(member);
      const bases = memberLevels?.isoBases;
      for (let j = 0; j < 8; ++j) array[j < 4 ? o + 4 + j : high + 4 + j - 4] = bases?.[j] ?? base;
      const vertexBase = source?.paged ? 0 : isoVertexBases[i];
      array[o + 8] = Math.floor(vertexBase / 65536);
      array[o + 9] = vertexBase % 65536;
      writeGroupBase(i, array);
    } else if ('tCylinder' in member) {
      // cylinders: no strides, and of one level: their sites' origin and scale (`dCylinderSites`) in the strides of
      // levels 4 to 7 (`segmentCylinderSites`)
      for (let j = 0; j < 4; ++j) array[high + 4 + j] = array[o + 12 + j];
      if (!source?.paged) return;
      // sticks', drawn from their balls' segments: their groups elsewhere (`segmentGroups`)
      writeGroupBase(i, array);
    }
  }
  return writeSegmentLod;
}
