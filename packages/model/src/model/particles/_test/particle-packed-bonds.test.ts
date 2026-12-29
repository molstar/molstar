/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import {
  forEachParticlePackedBond,
  getParticlePackedBondsLayout,
  packParticleBondsSteps,
} from '../particle-packed-bonds.js';

function pack(siteCount: number, pairs: readonly (readonly [number, number])[]) {
  const bonds = { count: pairs.length, a: pairs.map((p) => p[0]), b: pairs.map((p) => p[1]) };
  const steps = packParticleBondsSteps(siteCount, bonds);
  let step = steps.next();
  while (!step.done) step = steps.next();
  return step.value;
}

function unpack(siteCount: number, packed: ReturnType<typeof pack>, from?: number, to?: number) {
  const out: [number, number, number][] = [];
  forEachParticlePackedBond(siteCount, packed, (bond, a, b) => out.push([bond, a, b]), from, to);
  return out;
}

describe('packed bonds', () => {
  it('are a few bytes: two bits a site, an offset a bond', () => {
    // 0-1, 1-2, 1-4, 3-4 of 5 sites: a block's start, a word of counts, a word of offsets
    const packed = pack(5, [
      [0, 1],
      [2, 1],
      [4, 1],
      [3, 4],
    ]);
    expect(Array.from(packed.data)).toEqual([0, 0, 1 | (2 << 2) | (1 << 6), 1 | (1 << 8) | (3 << 16) | (1 << 24)]);
    expect(unpack(5, packed)).toEqual([
      [0, 0, 1],
      [1, 1, 2],
      [2, 1, 4],
      [3, 3, 4],
    ]);
    expect(pack(5, [])).toEqual({ count: 0, data: new Uint32Array(0) });
    expect(unpack(5, pack(5, []))).toEqual([]);
  });

  it('hold any number of bonds a site and any offset, each block read apart', () => {
    const n = 3_000_000;
    const pairs: [number, number][] = [];
    // offsets at the varints' ends, a site of 200 bonds, one of 3, one of 4
    for (const o of [1, 127, 128, 16383, 16384, 2097151, 2097152]) pairs.push([70, 70 + o]);
    for (let i = 1; i <= 200; ++i) pairs.push([64, 64 + i]);
    for (let i = 1; i <= 3; ++i) pairs.push([n - 1 - i, n - 1]);
    for (let i = 1; i <= 3; ++i) pairs.push([127, 127 + i]);
    for (let i = 1; i <= 4; ++i) pairs.push([128, 128 + i]);
    const expected = pairs.map((p) => [...p].sort((x, y) => x - y)).sort((x, y) => x[0] - y[0] || x[1] - y[1]);
    // given in any order and direction
    const packed = pack(n, pairs.map(([a, b], i) => (i % 2 ? [b, a] : [a, b]) as [number, number]).reverse());
    const all = unpack(n, packed);
    expect(all).toEqual(expected.map((p, i) => [i, ...p]));
    const { blocks } = getParticlePackedBondsLayout(n);
    expect([0, 1, 2, blocks - 1].flatMap((b) => unpack(n, packed, b * 64, Math.min(n, b * 64 + 64)))).toEqual(all);
    expect(() => unpack(n, packed, 3)).toThrow(/within a block/);
  });

  it('read no more than they say there are, of bytes not as packed', () => {
    const packed = pack(5, [
      [0, 1],
      [0, 2],
      [0, 3],
      [0, 4],
    ]);
    // the count of the first site's further bonds: 1, now over 200 million
    const data = packed.data.slice();
    const { stream } = getParticlePackedBondsLayout(5);
    new Uint8Array(data.buffer).set([0xff, 0xff, 0xff, 0x7f], stream * 4);
    expect(unpack(5, { count: packed.count, data }).length).toBe(4);
  });
});
