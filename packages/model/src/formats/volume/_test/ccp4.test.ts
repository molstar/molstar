/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Ludovic Autin <autin@scripps.edu>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it, vi, type MockInstance } from 'vitest';
import { Ccp4Header } from '@molstar/io/reader/ccp4/schema';
import { Cell } from '@molstar/core/math/geometry/spacegroup/cell';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { degToRad } from '@molstar/core/math/misc';
import { parse } from '@molstar/io/reader/ccp4/parser';
import { getCcp4Angles, volumeFromCcp4 } from '../ccp4.js';

function headerWithAngles(alpha: number, beta: number, gamma: number) {
  return { alpha, beta, gamma } as unknown as Ccp4Header;
}

describe('getCcp4Angles', () => {
  let warn: MockInstance;

  beforeEach(() => {
    warn = vi.spyOn(console, 'warn').mockImplementation(() => {});
  });

  afterEach(() => {
    warn.mockRestore();
  });

  it('passes valid angles through as radians', () => {
    const angles = getCcp4Angles(headerWithAngles(90, 90, 120));
    expect(angles[0]).toBeCloseTo(degToRad(90));
    expect(angles[1]).toBeCloseTo(degToRad(90));
    expect(angles[2]).toBeCloseTo(degToRad(120));
    expect(warn).not.toHaveBeenCalled();
  });

  it('assumes a right angle when the angles are unset', () => {
    // MRC volumes written by IMOD leave `cellb` at zero
    const angles = getCcp4Angles(headerWithAngles(0, 0, 0));
    for (let i = 0; i < 3; ++i) expect(angles[i]).toBeCloseTo(degToRad(90));
    expect(warn).toHaveBeenCalledTimes(3);
  });

  it('assumes a right angle for out of range angles', () => {
    const angles = getCcp4Angles(headerWithAngles(180, -5, NaN));
    for (let i = 0; i < 3; ++i) expect(angles[i]).toBeCloseTo(degToRad(90));
  });

  it('gives a usable cell for unset angles', () => {
    // zero angles would make the z2 basis term 0/0, giving a NaN transform
    const size = Vec3.create(6806.36, 9580.8, 3333.32);
    const cell = Cell.create(size, getCcp4Angles(headerWithAngles(0, 0, 0)));
    for (let i = 0; i < 16; ++i) {
      expect(Number.isFinite(cell.fromFractional[i])).toBe(true);
      expect(Number.isFinite(cell.toFractional[i])).toBe(true);
    }
    expect(cell.volume).toBeCloseTo(size[0] * size[1] * size[2]);
  });
});

describe('volumeFromCcp4', () => {
  it('makes a volume of a mode 6 map, its cells the unsigned 16-bit values', async () => {
    const values = [0, 1, 32768, 40000, 65534, 65535];
    const data = new Uint8Array(1024 + 2 * values.length);
    const dv = new DataView(data.buffer);
    const ints: [word: number, value: number][] = [
      ...[1, 2, 3].map((n, i): [number, number] => [i, n]), // NC, NR, NS
      [3, 6], // MODE
      ...[1, 2, 3].map((n, i): [number, number] => [7 + i, n]), // NX, NY, NZ
      ...[1, 2, 3].map((n, i): [number, number] => [16 + i, n]), // MAPC, MAPR, MAPS
      [22, 1], // ISPG
    ];
    for (const [word, value] of ints) dv.setInt32(word * 4, value, true);
    for (const word of [10, 11, 12]) dv.setFloat32(word * 4, word, true); // cell lengths
    for (const word of [13, 14, 15]) dv.setFloat32(word * 4, 90, true); // cell angles
    data.set([77, 65, 80, 32, 68, 65], 52 * 4); // 'MAP ', little endian
    values.forEach((v, i) => dv.setUint16(1024 + 2 * i, v, true));

    const parsed = await parse(data, 'test.mrc').run();
    if (parsed.isError) throw new Error(parsed.message);
    const { cells, stats } = (await volumeFromCcp4(parsed.result).run()).grid;

    expect(cells.data).toBeInstanceOf(Uint16Array);
    expect(cells.space.dimensions).toEqual([1, 2, 3]);
    expect(cells.space.get(cells.data, 0, 1, 2)).toBe(65535);
    expect(cells.space.get(cells.data, 0, 0, 1)).toBe(32768);
    expect(stats.min).toBe(0);
    expect(stats.max).toBe(65535);
  });
});
