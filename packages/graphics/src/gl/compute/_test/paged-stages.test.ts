/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { getLodPixelLevelsValue, LodNominalRadius } from '../../../geo/geometry/lod-levels.js';
import type { LodLevelsValue } from '../../renderable.js';
import {
  getDrawnStage,
  getPickedStage,
  getStageFloat,
  MemberCountMask,
  MemberInfo,
  MemberOffset,
  MemberNearest,
  PagedMemberRowWords,
  PagedStageRowWords,
  setMemberOffset,
  setMemberRow,
  setStageRow,
  getStageFadeBits,
  StageAnchor,
  StageByMask,
  StageByShift,
  StageClassMask,
  StageClassShift,
  StageFadeMask,
  StageFadeShift,
  StageMade,
  StageNear,
  StageReach,
  StageFlags,
  StageStandIn,
  isStageAnchor,
} from '../paged-stages.js';
import {
  createStageMaking,
  getPredictedRadius,
  getStoreStageRows,
  isSameRowScale,
  PagedStageTimes,
  setStageRowsMade,
} from '../../renderable/paged-stage-rows.js';

const row = (flags: number) => ({ object: 0, first: 0, count: 1, scale: 1, reach: 1, largest: 1, flags });

describe('paged-stages', () => {
  it('lays a member out in 16 B and a stage in 32 B', () => {
    expect(PagedMemberRowWords * 4).toBe(16);
    expect(PagedStageRowWords * 4).toBe(32);
  });

  it("writes a member's first stage row, its count and its flags", () => {
    const members = new Uint32Array(PagedMemberRowWords * 2);
    setMemberRow(members, 1, 8, 4, MemberNearest);
    const info = members[PagedMemberRowWords + MemberInfo];
    expect(info & MemberCountMask).toBe(4);
    expect(info & MemberNearest).toBe(MemberNearest);
  });

  it("writes a member's sphere's offset over its reach, its row's other words as they are", () => {
    const members = new Uint32Array(PagedMemberRowWords * 2);
    setMemberRow(members, 1, 8, 4, MemberNearest);
    const before = members.slice();
    setMemberOffset(members, 1, 30, -20, -5, 100);
    const o = PagedMemberRowWords;
    expect(members.subarray(0, o + MemberOffset)).toEqual(before.subarray(0, o + MemberOffset));
    const [xy, z] = members.subarray(o + MemberOffset, o + MemberOffset + 2);
    const read = [(xy << 16) >> 16, xy >> 16, (z << 16) >> 16].map((v) => (v / 32767) * 100);
    [30, -20, -5].forEach((v, i) => expect(read[i]).toBeCloseTo(v, 2));
    // no reach: none
    setMemberOffset(members, 1, 1, 2, 3, 0);
    expect(members).toEqual(before);
  });

  it("reads a part's classes once a writing, not once a stage (its getter may go over its members)", () => {
    const levels = getLodPixelLevelsValue(100_000, 3, 1, LodNominalRadius, 1, 3);
    let reads = 0;
    const n = 50;
    const part = {
      reaches: new Array(n).fill(1),
      levelsOf: () => levels,
      largestOf: () => 0,
      raster: false,
      get classSizes() {
        reads += 1;
        return [8, 16];
      },
    };
    const lod = { depthScale: 0.1, pixelSize: 0, version: 1, still: false, spread: 0 };
    getStoreStageRows([part], n, 4, lod);
    expect(reads).toBe(1);
  });

  it("classes a stage by the sizes of the part that draws it, not of its member's own", () => {
    const lod = { depthScale: 0.1, pixelSize: 0, version: 1, still: false, spread: 0 };
    const lv = (counts: number[]) =>
      Object.assign(
        counts.map((c, j) => [j * 10, (j + 1) * 10, c, 1, 1, 0]),
        { pixelSize: 1, radius: 1 },
      ) as unknown as LodLevelsValue;
    // level 0 the first part's, level 1 (none of the first's) the second's
    const a = { reaches: [1], levelsOf: () => lv([10, 0]), largestOf: () => 0, raster: false, classSizes: [8, 16] };
    const b = { reaches: [1], levelsOf: () => lv([0, 10]), largestOf: () => 0, raster: false, classSizes: [16, 32] };
    const { stages } = getStoreStageRows([a, b], 1, 2, lod);
    const at = (j: number) => {
      const o = j * PagedStageRowWords;
      return [stages[o], ((stages[o + StageFlags] >>> StageClassShift) & StageClassMask) - 1];
    };
    expect(at(0)).toEqual([0, 1]);
    expect(at(1)).toEqual([1, 0]);
  });

  it("holds a view's scale but for its last digits", () => {
    expect(isSameRowScale(0.0013149636900733174, 0.0013149636900733177)).toBe(true);
    expect(isSameRowScale(0.1, 0.10001)).toBe(false);
    expect(isSameRowScale(0, 0)).toBe(true);
    expect(isSameRowScale(0, 1e-9)).toBe(false);
    expect(isSameRowScale(1e-9, 0)).toBe(false);
    expect(isSameRowScale(NaN, 0.1)).toBe(false);
  });

  it('keeps sphere levels at their own distances by their ranges', () => {
    // each level from where the finer level's spheres are the pixel size across
    const levels = getLodPixelLevelsValue(100_000, 3, 1, LodNominalRadius, 1, 3);
    const part = { reaches: [1], levelsOf: () => levels, largestOf: () => 0, raster: false };
    const lod = { depthScale: 0.1, pixelSize: 0, version: 1, still: false, spread: 0 };
    const rows = getStoreStageRows([part], 1, 4, lod);
    // just past each level's own start: that level
    for (let j = 1; j < levels.length; ++j) {
      const y = levels[j][0] * 1.001;
      expect(getPickedStage(rows, 0, y / lod.depthScale), `level ${j}`).toBe(j);
      const before = levels[j][0] * 0.999;
      expect(getPickedStage(rows, 0, before / lod.depthScale), `before level ${j}`).toBe(j - 1);
    }
  });

  it('clamps a member of more levels than the stages to its last stage: a level past it drawn there, not culled', () => {
    const compact = getLodPixelLevelsValue(100_000, 3, 1, LodNominalRadius, 1, 3);
    // six levels, each 2.35 times the one before from 1.13 Å a pixel
    const starts = [0, ...[0, 1, 2, 3, 4].map((k) => 1.13 * 2.35 ** k)];
    const six = Object.assign(
      starts.map((min, j) => [min, starts[j + 1] ?? Infinity, 1000 >> j, 1 + j, 1 << j, 0]),
      { pixelSize: compact.pixelSize, radius: compact.radius },
    ) as unknown as LodLevelsValue;
    const part = { reaches: [1], levelsOf: () => six, largestOf: () => 0, raster: false };
    const lod = { depthScale: 0.1, pixelSize: 0, version: 1, still: false, spread: 0 };
    const rows = getStoreStageRows([part], 1, 4, lod);
    expect(rows.members[MemberInfo] & MemberCountMask).toBe(4);
    for (let k = 0; k < starts.length; ++k) {
      const y = starts[k] * 1.001;
      const stage = getPickedStage(rows, 0, y / lod.depthScale);
      expect(stage, `level ${k}`).toBe(Math.min(k, 3));
    }
  });

  it('picks a stage by its near end, the next one its far', () => {
    const members = new Uint32Array(PagedMemberRowWords);
    const stages = new Uint32Array(PagedStageRowWords * 3);
    setMemberRow(members, 0, 0, 3, 0);
    const nears = [0, 10, 10];
    for (let s = 0; s < 3; ++s) setStageRow(stages, s, row(StageMade), nears[s]);
    expect(getStageFloat(stages, 1, StageNear)).toBe(10);
    const rows = { members, stages };
    expect(getPickedStage(rows, 0, 5)).toBe(0);
    // an empty stage (its near the next's) skipped
    expect(getPickedStage(rows, 0, 10)).toBe(2);
    setStageRow(stages, 0, row(StageMade), 1);
    expect(getPickedStage(rows, 0, 0.5)).toBe(-1);
  });

  it('draws a stage not made by the next coarser made one that may stand in, else the next finer made one', () => {
    const members = new Uint32Array(PagedMemberRowWords);
    const stages = new Uint32Array(PagedStageRowWords * 4);
    setMemberRow(members, 0, 0, 4, 0);
    const set = (flags: number[]) => flags.forEach((f, s) => setStageRow(stages, s, row(f), s));
    const anchor = StageMade | StageAnchor;
    set([StageMade, 0, StageMade | StageStandIn, anchor]);
    expect(getDrawnStage(members, stages, 0, 1)).toBe(2);
    // the coarser may not stand in: the finer made one
    set([StageMade, 0, StageMade, anchor]);
    expect(getDrawnStage(members, stages, 0, 1)).toBe(0);
    // none finer made: the coarser one whatever its flag (never a hole), the anchor at last
    set([0, 0, 0, anchor]);
    expect(getDrawnStage(members, stages, 0, 0)).toBe(3);
    set([StageMade, StageMade, StageMade, anchor]);
    for (let s = 0; s < 4; ++s) expect(getDrawnStage(members, stages, 0, s)).toBe(s);
  });

  it("writes a stage's corrected reach: its member's reach with its largest sphere at the stage's scale", () => {
    const levels = getLodPixelLevelsValue(100_000, 3, 1, LodNominalRadius, 1, 3);
    const lod = { depthScale: 0.1, pixelSize: 0, version: 1, still: false, spread: 0.5 };
    const part = { reaches: [4], levelsOf: () => levels, largestOf: () => 1.5, raster: false };
    const rows = getStoreStageRows([part], 1, 4, lod);
    for (let j = 0; j < 4; ++j) {
      const want = 4 + 1.5 * (levels[j][3] - 1);
      expect(getStageFloat(rows.stages, j, StageReach)).toBeCloseTo(want, 4);
    }
    // the member's largest over its stages: the records predicted by it
    expect(rows.reaches[0]).toBeCloseTo(4 + 1.5 * (levels[3][3] - 1), 4);
    expect(levels[3][3]).toBeGreaterThan(6.9);
  });

  it("predicts a member's records by its stages' largest reach or its own, times the instances' largest scale", () => {
    // a box's half diagonal 10 and a reach of 4; a stage's 34 (its spheres 20 times the largest of 1.5 more)
    expect(getPredictedRadius(14, 4, 34, 3)).toBe(10 + 34 * 3);
    // none past its own: its own reach times the scale too (an instance of scale 3 reaches 12)
    expect(getPredictedRadius(14, 4, 4, 3)).toBe(10 + 4 * 3);
    // a scale under 1 counted as 1
    expect(getPredictedRadius(14, 4, 34, 0.5)).toBe(44);
    expect(getPredictedRadius(14, 4, 4, 0.5)).toBe(14);
  });

  it('makes a stage where wanted, lets it go once not wanted for the cooldown, the anchor never', () => {
    const making = createStageMaking();
    const cooldown = PagedStageTimes.letGoCooldownMs;
    // nothing made at first; a want made at the next update, the nearest first (a make that may wait)
    expect(making.isMade(0, 1)).toBe(false);
    making.want(0, 2, 50);
    making.want(0, 1, 10);
    const order: number[] = [];
    expect(making.update(0, (_, j) => (order.push(j), j !== 2))).toBe(true);
    expect(order).toEqual([1, 2]);
    expect([making.isMade(0, 1), making.isMade(0, 2)]).toEqual([true, false]);
    // wanted again: the one not made yet made; kept within the cooldown since its last want
    making.want(0, 2, 50);
    expect(making.update(100)).toBe(true);
    expect(making.isMade(0, 2)).toBe(true);
    expect(making.update(cooldown)).toBe(false);
    expect(making.isMade(0, 1)).toBe(true);
    // past it: stage 1 (last wanted at 0) let go, stage 2 (at 100) not yet
    expect(making.update(cooldown + 1)).toBe(true);
    expect([making.isMade(0, 1), making.isMade(0, 2)]).toEqual([false, true]);
    expect(making.update(cooldown + 101)).toBe(true);
    expect(making.isMade(0, 2)).toBe(false);
    // none let go (`letGo` false: no object frees its geometry), however long not wanted; a member of thousands
    making.want(5000, 3, 1);
    expect(making.update(0, undefined, false)).toBe(true);
    expect(making.update(cooldown * 9, undefined, false)).toBe(false);
    expect([making.isMade(5000, 3), making.isMade(5000, 2), making.isMade(9000, 3)]).toEqual([true, false, false]);
    // some may be let go from now on: not at once (its wants not told meanwhile), past a cooldown
    expect(making.update(cooldown * 10)).toBe(false);
    expect(making.isMade(5000, 3)).toBe(true);
    expect(making.update(cooldown * 11 + 1)).toBe(true);
    expect(making.isMade(5000, 3)).toBe(false);

    // the rows: a stage not made drawn by its stand-in, the anchor made whatever was wanted
    const levels = getLodPixelLevelsValue(100_000, 3, 1, LodNominalRadius, 1, 3);
    const part = { reaches: [1], levelsOf: () => levels, largestOf: () => 0, raster: false };
    const lod = { depthScale: 0.1, pixelSize: 0, version: 1, still: false, spread: 0.5 };
    const rows = getStoreStageRows([part], 1, 4, lod, () => false);
    const flags = (j: number) => rows.stages[j * PagedStageRowWords + 7];
    expect([0, 1, 2].map((j) => flags(j) & StageMade)).toEqual([0, 0, 0]);
    expect(flags(3) & (StageMade | StageAnchor)).toBe(StageMade | StageAnchor);
    expect([0, 1, 2, 3, 4].map((j) => isStageAnchor(rows, 0, j))).toEqual([false, false, false, true, false]);
    // a member of no levels: its one stage
    const none = getStoreStageRows([{ ...part, levelsOf: () => undefined }], 1, 4, lod, () => false);
    expect([0, 1].map((j) => isStageAnchor(none, 0, j))).toEqual([true, false]);
  });

  it("predicts a stage's region by the distances of the stages it is drawn for, a stage wanted by its own", () => {
    const levels = getLodPixelLevelsValue(100_000, 3, 1, LodNominalRadius, 1, 3);
    const part = { reaches: [1], levelsOf: () => levels, largestOf: () => 0, raster: false };
    const lod = { depthScale: 0.1, pixelSize: 0, version: 1, still: false, spread: 0.5 };
    const all = getStoreStageRows([part], 1, 4, lod);
    // all made: a region's distances its stage's
    expect(Array.from(all.ranges)).toEqual(Array.from(all.mapped));
    // stage 1 not made: drawn by stage 2 (the next coarser made, standing in), its region from stage 1's least to its
    // own end; stage 1's region at no distance
    const rows = getStoreStageRows([part], 1, 4, lod, (_, j) => j !== 1);
    expect(getDrawnStage(rows.members, rows.stages, 0, 1)).toBe(2);
    expect(Array.from(rows.mapped)).toEqual(Array.from(all.mapped));
    expect([rows.ranges[2], rows.ranges[3]]).toEqual([Infinity, -Infinity]);
    expect([rows.ranges[4], rows.ranges[5]]).toEqual([all.mapped[2], all.mapped[5]]);
    for (const k of [0, 1, 6, 7]) expect(rows.ranges[k]).toBe(all.mapped[k]);
    // the same written in place over the rows of all made (a make or a let-go), and back
    expect(setStageRowsMade(all, (_, j) => j !== 1)).toBe(true);
    expect(Array.from(all.stages)).toEqual(Array.from(rows.stages));
    expect(Array.from(all.ranges)).toEqual(Array.from(rows.ranges));
    expect(setStageRowsMade(all, (_, j) => j !== 1)).toBe(false);
    expect(setStageRowsMade(all, () => true)).toBe(true);
    expect(Array.from(all.ranges)).toEqual(Array.from(all.mapped));
  });

  it("starts a band no nearer than the boundary before it, its share the cull's 8 bits on the CPU too", () => {
    const levels = getLodPixelLevelsValue(100_000, 3, 1, LodNominalRadius, 1, 3);
    const lod = { depthScale: 0.1, pixelSize: 0, version: 1, still: false, spread: 0 };
    const rowsOf = (fade: number) =>
      getStoreStageRows(
        [
          {
            reaches: [1],
            levelsOf: () => Object.assign([...levels], { ...levels, fade }) as LodLevelsValue,
            largestOf: () => 0,
            raster: false,
          },
        ],
        1,
        4,
        lod,
      );
    const shareOf = (rows: ReturnType<typeof getStoreStageRows>, j: number) =>
      ((rows.stages[j * PagedStageRowWords + StageFlags] >>> StageFadeShift) & StageFadeMask) / StageFadeMask;
    // a share whole: each band clamped to start past the boundary before it (level 1's from 0 on: none before)
    const whole = rowsOf(1);
    for (let j = 2; j < 4; ++j) {
      const near = getStageFloat(whole.stages, j, StageNear);
      const before = getStageFloat(whole.stages, j - 1, StageNear);
      expect(near * (1 - shareOf(whole, j)), `stage ${j}`).toBeGreaterThanOrEqual(before);
      // the predicted range's start the cull's band start
      expect(whole.mapped[j * 2]).toBeCloseTo(near * (1 - shareOf(whole, j)), 3);
    }
    // a share not on the 8 bits' steps: the CPU's range by the rounded share the cull reads
    const odd = rowsOf(0.1234);
    const near = getStageFloat(odd.stages, 2, StageNear);
    expect(shareOf(odd, 2)).toBeCloseTo(Math.round(0.1234 * 255) / 255, 6);
    expect(odd.mapped[4]).toBeCloseTo(near * (1 - shareOf(odd, 2)), 3);
  });

  it('writes where a band is taken only with a band', () => {
    const byOf = (bits: number) => (bits >>> StageByShift) & StageByMask;
    expect(byOf(getStageFadeBits(0, 0, 2))).toBe(0);
    expect(byOf(getStageFadeBits(0.2, 0, 2))).toBe(2);
  });

  it('gives a stage that ends where it starts no band, the one after it its own, from the stage before both', () => {
    const levels = getLodPixelLevelsValue(100_000, 3, 1, LodNominalRadius, 1, 3);
    const lod = { depthScale: 0.1, pixelSize: 0, version: 1, still: false, spread: 0 };
    // level 2 again as level 3: two stages of one start
    const same = Object.assign([...levels], { ...levels, 3: levels[2], fade: 0.3 }) as LodLevelsValue;
    const rows = getStoreStageRows(
      [{ reaches: [1], levelsOf: () => same, largestOf: () => 0, raster: false }],
      1,
      4,
      lod,
    );
    const shareOf = (j: number) =>
      (rows.stages[j * PagedStageRowWords + StageFlags] >>> StageFadeShift) & StageFadeMask;
    expect(shareOf(2)).toBe(0);
    expect(shareOf(3)).toBeGreaterThan(0);
    expect(getStageFloat(rows.stages, 3, StageNear) * (1 - shareOf(3) / StageFadeMask)).toBeGreaterThanOrEqual(
      getStageFloat(rows.stages, 1, StageNear),
    );
  });
});
