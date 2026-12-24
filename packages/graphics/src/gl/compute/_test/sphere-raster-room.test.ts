/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { getLeastChunks, getLeastChunksOfSlots } from '../../renderable/merged-culler.js';
import { getChunkCapacity, getChunkRoom, getInitialChunkCapacity, shareChunks } from '../sphere-raster.js';

describe("the room for a merged object's sphere raster chunks", () => {
  it('twice a small need, a large one and no more than 128 MB', () => {
    expect(getChunkRoom(1000)).toBe(2000);
    expect(getChunkRoom(35_000_000) - 35_000_000).toBe((128 * 1024 * 1024) / 32);
  });

  it('starts with room for a first frame of all instances, some of several chunks', () => {
    // the yeast cell's spheres: its copies, and the chunks its first frame needs
    const capacity = getInitialChunkCapacity(31_461_512);
    expect(getChunkRoom(35_210_874)).toBeLessThanOrEqual(capacity);
    expect(capacity * 32).toBeLessThan(1.3e9);
    expect(getInitialChunkCapacity(10)).toBe(65536);
  });

  it('has room for the least of now, not of when a count was read back', () => {
    // a near view's count kept, then a jump out: the regions' rooms, and the least with them, grown
    const grown = 652_500;
    expect(getChunkCapacity(grown, 250_000, 4_000_000)).toBe(grown);
    expect(getChunkCapacity(grown, 1_000_000, 4_000_000)).toBe(getInitialChunkCapacity(1_000_000));
    // copies added since a count was held to all there were
    expect(getChunkCapacity(470_000, 493_500, 493_500)).toBe(493_500);
    expect(getChunkCapacity(undefined, 1_000_000, 1_500_000)).toBe(1_500_000);
  });

  it("takes an instance's least at the coarsest level its target has spheres at, not at its finest", () => {
    // two targets by three levels: 6,400, 640 and 64 spheres, and 6,400 and 128 that has a level less
    const records = Uint32Array.from([6400, 6400, 640, 128, 64, 0], (n) => n * 6);
    expect([0, 1].map((s) => getLeastChunks(records, 1, s, 2, 3))).toEqual([1, 2]);
    // of one level alone: its own; none: none
    expect(getLeastChunks(Uint32Array.of(3000 * 6, 0, 0), 1, 0, 1, 3)).toBe(47);
    expect(getLeastChunks(new Uint32Array(3), 1, 0, 1, 3)).toBe(0);
  });

  it('takes the instances of most chunks for the slots there are', () => {
    // 10,000 copies of 3,000 spheres without levels, 47 chunks each, and as many of one
    const instances = new Map([
      [1, 10_000],
      [47, 10_000],
    ]);
    expect(getLeastChunksOfSlots(instances, 40_000)).toBe(480_000);
    expect(getLeastChunksOfSlots(instances, 12_000)).toBe(472_000);
    expect(getLeastChunksOfSlots(instances, 5_000)).toBe(235_000);
  });

  it('gives every object its least before any more, within the largest buffer', () => {
    expect(shareChunks([10, 20], [5, 5], 30)).toEqual([10, 20]);
    const most = 67_000_000;
    const least = [20_000_000, 30_000_000];
    const shared = shareChunks([60_000_000, 38_000_000], least, most);
    expect(shared[0] + shared[1]).toBeLessThanOrEqual(most);
    expect(shared[0] + shared[1]).toBeGreaterThan(most - 3);
    shared.forEach((c, i) => expect(c).toBeGreaterThanOrEqual(least[i]));
    expect(shared[0]).toBeGreaterThan(shared[1]);
    // one that has no less to take whole, one wanting less than its least no more than it wants
    expect(shareChunks([40, 100, 4], [40, 10, 8], 100)).toEqual([40, 56, 4]);
    // the least alone too many
    expect(shareChunks([90, 90], [60, 60], 60)).toEqual([30, 30]);
  });
});
