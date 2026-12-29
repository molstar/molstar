/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import type { OcclusionPyramid } from '../cell-cull.js';
import { createCulledAgainst } from '../culled-against.js';

let version = 0;
/** levels built as `of` was shown, `now` being: `isSettled` those of a frame that lacks nothing */
const build = (now: number, isSettled = false, of = now) =>
  ({ version: ++version, now, of, isSettled }) as OcclusionPyramid;

describe('whether what a view culled holds', () => {
  it('does where it is tested against no levels, now and then', () => {
    const culled = createCulledAgainst();
    expect(culled.holds(undefined)).toBe(true);
    expect(culled.holds(build(1, true))).toBe(false);
    culled.set(build(1, true));
    expect(culled.holds(undefined)).toBe(false);
    culled.set(undefined);
    expect(culled.holds(undefined)).toBe(true);
    expect(culled.holds(build(1, true))).toBe(false);
  });

  it('does once a second phase tested the rest in the frame, till another is shown', () => {
    const culled = createCulledAgainst();
    // levels of the view before
    culled.set(build(2, false, 1));
    expect(culled.holds(build(2))).toBe(false);
    culled.complete();
    expect(culled.holds(build(2))).toBe(true);
    // an object before it hidden: levels of before, then of now
    expect(culled.holds(build(3, false, 2))).toBe(false);
    culled.set(build(3, false, 2));
    expect(culled.holds(build(3))).toBe(false);
    culled.complete();
    expect(culled.holds(build(3))).toBe(true);
  });

  it('does without one once made against settled levels, of whichever build after', () => {
    const culled = createCulledAgainst();
    culled.set(build(2, false, 1));
    // of a frame that lacks what the levels before hid
    culled.set(build(2));
    expect(culled.holds(build(2, true))).toBe(false);
    const settled = build(2, true);
    culled.set(settled);
    expect(culled.holds(settled)).toBe(true);
    expect(culled.holds(build(2, true))).toBe(true);
    // what is shown another: a cull of before counts for none
    expect(culled.holds({ ...settled, now: 3, isSettled: false })).toBe(false);
    culled.set({ ...settled, now: 3, isSettled: false });
    expect(culled.holds(build(3))).toBe(false);
  });

  it('tells the very levels of the last cull from another build of the same', () => {
    const culled = createCulledAgainst();
    const pyramid = build(1);
    expect(culled.isLast(pyramid)).toBe(false);
    culled.set(pyramid);
    expect(culled.isLast(pyramid)).toBe(true);
    expect(culled.isLast({ ...pyramid, now: 2 })).toBe(false);
    expect(culled.isLast(build(1))).toBe(false);
    expect(culled.isLast(undefined)).toBe(false);
    culled.set(undefined);
    expect(culled.isLast(pyramid)).toBe(false);
  });
});
