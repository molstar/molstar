/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { forEachPageMember, NoPageMember, packPageMembers, ScaleByParticle } from '../compute/page-members.js';

/** the members and scales of `count` particles as `packPageMembers`' runs say, none -1 */
function unpack(page: ReturnType<typeof packPageMembers>, count: number) {
  const out = Array.from({ length: count }, () => [-1, 1]);
  forEachPageMember(page, count, (j, m, s) => (out[j] = [m, s]));
  return out;
}

describe("a page's members packed", () => {
  it('are a word a run, one of none where particles are left out', () => {
    const runs = [2, 10, 5, 1, 12, 20, 65534, 1, 40, 50, 5, 1];
    const page = packPageMembers(100, runs, 0, 3);
    expect(page).toMatchObject({ runCount: 6, scales: 0, maxScale: 1 });
    expect([...page.words]).toEqual(
      [
        [0, NoPageMember],
        [2, 5],
        [12, 65534],
        [32, NoPageMember],
        [40, 5],
        [90, NoPageMember],
      ].map(([first, m]) => first * 65536 + m),
    );
    expect([...page.list]).toEqual([5, 65534]);
    const got = unpack(page, 100);
    expect(got[1]).toEqual([-1, 1]);
    expect(got[31]).toEqual([65534, 1]);
    expect(got[39]).toEqual([-1, 1]);
    expect(got[89]).toEqual([5, 1]);
    expect(got[90]).toEqual([-1, 1]);
  });

  it('have a scale a run where one is not 1', () => {
    const page = packPageMembers(80, [0, 40, 3, 1, 40, 40, 4, 2.5], 0, 2);
    expect(page).toMatchObject({ runCount: 2, scales: 2, maxScale: 2.5 });
    expect(page.words.length).toBe(4);
    expect(unpack(page, 80)[39]).toEqual([3, 1]);
    expect(unpack(page, 80)[40]).toEqual([4, 2.5]);
  });

  it('are two a word a particle where the runs are many, or the scales are the particles own', () => {
    const count = 65;
    const many = Array.from({ length: count }, (_, i) => [i, i % 3 === 2 ? 0 : 1, i % 3, 1]).filter((r) => r[1] > 0);
    const page = packPageMembers(count, many.flat(), 0, many.length);
    expect(page).toMatchObject({ runCount: 0, scales: 0, maxScale: 1 });
    expect(page.words.length).toBe(33);
    expect(unpack(page, count)).toEqual(Array.from({ length: count }, (_, i) => [i % 3 === 2 ? -1 : i % 3, 1]));

    // one run of its particles' scales, one of its own, one scale not above 0
    const scaled = packPageMembers(count, [0, 30, 1, ScaleByParticle, 35, 30, 2, 3], 0, 2, (j) =>
      j === 4 ? 0 : 1 + j,
    );
    expect(scaled).toMatchObject({ runCount: 0, scales: 33, maxScale: 30 });
    const got = unpack(scaled, count);
    expect([got[4], got[29], got[30], got[35]]).toEqual([
      [1, 1],
      [1, 30],
      [-1, 1],
      [2, 3],
    ]);
  });

  it("are a page's runs among others'", () => {
    const runs = [0, 80, 9, 1, 0, 80, 7, 1, 0, 80, 8, 1];
    expect([...packPageMembers(80, runs, 1, 2).list]).toEqual([7]);
    // none: left out whole
    const none = packPageMembers(80, runs, 1, 1);
    expect(none).toMatchObject({ runCount: 1, maxScale: 0 });
    expect(none.list.length).toBe(0);
    expect(unpack(none, 80).every(([m]) => m === -1)).toBe(true);
  });
});
