/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { parseXtc } from '../xtc/parser.js';
import { concat, xtcFrame, XtcOffset, XtcShapes } from './xtc-file.js';

async function read(data: Uint8Array) {
  const r = await parseXtc(data).run();
  if (r.isError) throw new Error(r.message);
  return r;
}

async function errorOf(data: Uint8Array) {
  const r = await parseXtc(data).run();
  return r.isError ? r.message : 'no error';
}

/** `frame` with the 32-bit integer at `offset` changed. */
function withInt(frame: Uint8Array, offset: number, value: number) {
  const changed = frame.slice();
  new DataView(changed.buffer).setInt32(offset, value);
  return changed;
}

/** Å, to the format's step, as the reader gives them: the two single-precision roundings of nm, then Å. */
const toAngstrom = (xyz: ArrayLike<number>, precision: number) =>
  Array.from(xyz, (v) => {
    const scaled = Math.fround(Math.fround(v) * precision);
    const steps = Math.trunc(Math.fround(v >= 0 ? scaled + 0.5 : scaled - 0.5));
    return Math.fround(Math.fround(steps * (1 / precision)) * 10) + 0;
  });

const interleaved = ({ count, x, y, z }: { count: number; x: Float32Array; y: Float32Array; z: Float32Array }) =>
  Array.from({ length: count * 3 }, (_, i) => [x, y, z][i % 3][Math.floor(i / 3)] + 0);

const plain = (time = 0) => xtcFrame({ xyz: [1, 2, 3, 4, 5, 6], time });
const water = (time = 0, magic: 1995 | 2023 = 1995) => xtcFrame({ xyz: XtcShapes.water(30), time, magic });

describe('xtc: coordinates', () => {
  it("reads a frame GROMACS's own code compressed", async () => {
    // three waters and an atom far from them, made up here, through `xdr3dfcoord` at 1000 steps a nm
    const body =
      '0000000a447a0000fffffe0c00000239fffffedb00000776000008ca00000465000000160000002' +
      '69201bf6149910e3c7f9a12622f7a1db56cfd184821ab0325209ad485bf6363fc4722b59200210000';
    const bytes = Uint8Array.from(body.match(/../g)!, (h) => parseInt(h, 16));
    const xyz = [
      [0.126, 0.639, 0.322, 0.187, 0.713, 0.355, 0.036, 0.677, 0.31],
      [1.861, 0.569, -0.274, 1.91, 0.65, -0.293, 1.77, 0.592, -0.255],
      [0.61, 1.208, 0.733, 0.689, 1.262, 0.704, 0.532, 1.262, 0.703],
      [-0.5, 2.25, 1.125],
    ].flat();
    const ours = xtcFrame({ xyz });
    expect(ours.subarray(XtcOffset.count)).toEqual(bytes);
    const { result } = await read(concat([ours.subarray(0, XtcOffset.count), bytes]));
    expect(interleaved(result.frames[0])).toEqual(toAngstrom(xyz, 1000));
  });

  // the last: ranges over 24 bits, each number on its own
  for (const precision of [100, 1000, 1e6, 1e7]) {
    for (const [name, shape] of Object.entries(XtcShapes)) {
      it(`reads ${name} at ${precision} steps a nm`, async () => {
        for (const count of [10, 11, 500]) {
          const xyz = shape(count);
          const { result, warnings } = await read(xtcFrame({ xyz, precision }));
          expect(interleaved(result.frames[0])).toEqual(toAngstrom(xyz, precision));
          expect(warnings).toEqual([]);
        }
      });
    }
  }

  it('reads ranges just under 24 bits, whose products and remainders take all of 32', async () => {
    // 14 nm at a millionth of a nm; so do 140 nm at 100,000 steps
    const xyz = XtcShapes.scattered(500, undefined, 14);
    const { result } = await read(xtcFrame({ xyz, precision: 1e6 }));
    expect(interleaved(result.frames[0])).toEqual(toAngstrom(xyz, 1e6));
  });

  it('reads ranges up to 31 bits', async () => {
    const xyz = XtcShapes.scattered(100, undefined, 2);
    for (const precision of [2 ** 28, 2 ** 29, 2 ** 30 - 2 ** 24]) {
      const { result } = await read(xtcFrame({ xyz, precision }));
      expect(interleaved(result.frames[0])).toEqual(toAngstrom(xyz, precision));
    }
  });

  it('reads frames of a 64-bit size (2023) as those of a 32-bit one, and both in one file', async () => {
    const { result } = await read(concat([water(1), water(2, 2023), water(3), plain(4)]));
    expect(result.times).toEqual([1, 2, 3, 4]);
    expect(result.frames[1]).toEqual(result.frames[0]);
    expect(result.frames[2]).toEqual(result.frames[0]);
    expect(interleaved(result.frames[3])).toEqual([10, 20, 30, 40, 50, 60]);
    expect(result.boxes[1]).toEqual(new Float32Array([10, 0, 0, 0, 10, 0, 0, 0, 10]));
  });

  it('reads a file in a view of a larger buffer, and no further', async () => {
    const file = concat([water(1), water(2)]);
    // what follows the view is a frame as well
    const all = concat([new Uint8Array(3).fill(7), file, water(3)]);
    const view = all.subarray(3, 3 + file.length);
    expect((await read(view)).result).toEqual((await read(file)).result);
  });
});

describe('xtc: what is not a whole frame', () => {
  for (const [name, last] of [
    ['plain', plain(2)],
    ['compressed', water(2)],
    ['64-bit', water(2, 2023)],
  ] as const) {
    it(`leaves out a last ${name} frame cut at any byte, with a warning`, async () => {
      const first = water(1);
      const whole = await read(first);
      for (let cut = 1; cut < last.length; cut++) {
        // cut as a view too: the rest of the frame is there, past the end
        const { result, warnings } = await read(concat([first, last]).subarray(0, first.length + cut));
        expect(result).toEqual(whole.result);
        expect(warnings).toEqual(['The file ends inside frame 2, which is left out.']);
      }
    });

    it(`fails on a first ${name} frame cut at any byte`, async () => {
      for (let cut = 0; cut < last.length; cut++) {
        expect(await errorOf(last.subarray(0, cut))).toContain('frame 1 (at byte 0): the file ends inside it');
      }
    });
  }

  const bad: [string, Uint8Array, string][] = [
    ['another magic number', withInt(plain(), XtcOffset.magic, 1993), 'magic number is 1993'],
    ['a negative atom count', withInt(plain(), XtcOffset.atoms, -1), 'atom count is -1'],
    ['two atom counts', withInt(plain(), XtcOffset.count, 3), 'atom count is 2, then 3'],
    ['no precision', withInt(water(), XtcOffset.precision, 0), 'precision is 0'],
    ['a maximum below the minimum', withInt(water(), XtcOffset.max, -(2 ** 30)), 'range of its coordinates'],
    ['a range over 31 bits', withInt(water(), XtcOffset.min, -(2 ** 31)), 'range of its coordinates'],
    ['a small index below the first', withInt(water(), XtcOffset.smallIndex, 8), 'small sizes is 8'],
    ['a small index past the last', withInt(water(), XtcOffset.smallIndex, 73), 'small sizes is 73'],
    ['a negative size', withInt(water(), XtcOffset.size, -92), 'size of its coordinates'],
    ['a negative 64-bit size', withInt(water(0, 2023), XtcOffset.size, -1), 'size of its coordinates'],
    ['a size over 4 GB', withInt(water(0, 2023), XtcOffset.size, 1), 'size of its coordinates'],
    ['a size too small for the atoms', withInt(water(), XtcOffset.size, 7), 'size of its coordinates'],
    ['fewer bytes than its atoms take', withInt(water(), XtcOffset.size, 60), 'longer than their size'],
    // the count changed in both places: 29 atoms end inside the last water
    [
      'atoms past its count',
      withInt(withInt(water(), XtcOffset.atoms, 29), XtcOffset.count, 29),
      'more atoms than its count',
    ],
  ];
  for (const [name, frame, message] of bad) {
    it(`fails on ${name}, in the first frame or a later one`, async () => {
      expect(await errorOf(concat([frame, water()]))).toContain(`frame 1 (at byte 0): `);
      const good = water();
      const later = await errorOf(concat([good, frame, water()]));
      expect(later).toContain(`frame 2 (at byte ${good.length}): `);
      expect(later).toContain(message);
    });
  }

  it('fails on, and never hangs or overruns with, compressed bytes that are noise', async () => {
    const noise = water();
    for (let seed = 1; seed <= 200; seed++) {
      for (let i = XtcOffset.size + 4; i < noise.length; i++) noise[i] = Math.imul(i * 7 + seed, 0x9e3779b1) >>> 24;
      const r = await parseXtc(concat([noise, water()])).run();
      // noise may be a frame by chance: it has the frame's count then
      if (!r.isError) expect(r.result.frames.map((f) => f.count)).toEqual([30, 30]);
    }
  });
});
