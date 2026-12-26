/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { parseDcd } from '../dcd/parser.js';
import { parseTrr } from '../trr/parser.js';

/**
 * A DCD of one atom as a Fortran program writes it, in either byte order: the text (`CORD`, the title) in its own order
 * whichever the numbers have.
 */
function createDcdData({ little = false, charmm = false } = {}) {
  const parts: number[] = [];
  const put = (n: number, write: (dv: DataView) => void) => {
    const dv = new DataView(new ArrayBuffer(n));
    write(dv);
    for (let i = 0; i < n; i++) parts.push(dv.getUint8(i));
  };
  const int = (...v: number[]) => v.forEach((x) => put(4, (dv) => dv.setInt32(0, x, little)));
  const float = (x: number) => put(4, (dv) => dv.setFloat32(0, x, little));
  const double = (x: number) => put(8, (dv) => dv.setFloat64(0, x, little));
  const text = (t: string) => [...t].forEach((c) => parts.push(c.charCodeAt(0)));

  int(84);
  text('CORD');
  // NSET, ISTART, NSAVC, five zeros, NAMNF
  int(1, 10, 5, 0, 0, 0, 0, 0, 0);
  // CHARMM's: the time step a float, then whether a cell block follows; X-PLOR's: a double
  if (charmm) {
    float(0.5);
    int(1, 0, 0, 0, 0, 0, 0, 0, 0, 24);
  } else {
    double(0.5);
    int(0, 0, 0, 0, 0, 0, 0, 0, 0);
  }
  int(84);
  int(164, 2);
  text('A TITLE'.padEnd(80));
  text('OF TWO LINES'.padEnd(80));
  int(164);
  int(4, 1, 4);
  if (charmm) {
    int(48);
    // a, gamma, b, beta, alpha, c
    for (const v of [50, 90, 60, 100, 90, 70]) double(v);
    int(48);
  }
  for (const v of [0.1, 0.2, 0.3]) {
    int(4);
    float(v);
    int(4);
  }
  return new Uint8Array(parts);
}

describe('dcd reader', () => {
  it('basic', async () => {
    const data = createDcdData();
    const parsed = await parseDcd(data).run();

    if (parsed.isError) {
      throw new Error(parsed.message);
    }

    const dcdFile = parsed.result;
    const { header, frames } = dcdFile;

    expect(header.NSET).toBe(1);
    expect(header.NATOM).toBe(1);

    expect(frames[0].x[0]).toBeCloseTo(0.1, 0.0001);
    expect(frames[0].y[0]).toBeCloseTo(0.2, 0.0001);
    expect(frames[0].z[0]).toBeCloseTo(0.3, 0.0001);
  });

  for (const little of [true, false])
    for (const charmm of [true, false])
      it(`${little ? 'little' : 'big'}-endian, ${charmm ? "CHARMM's" : "X-PLOR's"}: its text, step, cell, atoms`, async () => {
        const parsed = await parseDcd(createDcdData({ little, charmm })).run();
        if (parsed.isError) throw new Error(parsed.message);
        const { header, frames } = parsed.result;
        expect(header).toMatchObject({ NSET: 1, ISTART: 10, NSAVC: 5, NAMNF: 0, NATOM: 1, DELTA: 0.5 });
        expect(header.TITLE.split(/ {2,}/)).toEqual(['A TITLE', 'OF TWO LINES', '']);
        expect(frames[0].cell).toEqual(charmm ? [50, 90, 60, 100, 90, 70] : undefined);
        expect([frames[0].x[0], frames[0].y[0], frames[0].z[0]]).toEqual([0.1, 0.2, 0.3].map(Math.fround));
      });

  it('a Node Buffer (its `slice` is a view) reads the same and stays as it is', async () => {
    const bytes = createDcdData();
    const alone = await parseDcd(bytes).run();
    for (const at of [0, 1]) {
      const all = Buffer.alloc(bytes.length + at, 0);
      all.set(bytes, at);
      const buffer = all.subarray(at);
      const read = await parseDcd(buffer).run();
      if (read.isError || alone.isError) throw new Error('not read');
      expect(read.result).toEqual(alone.result);
      expect(new Uint8Array(buffer)).toEqual(bytes);
    }
  });
});

describe('trajectories in a view of a larger buffer', () => {
  /** The bytes at an offset, as a file inside an archive is. */
  const inside = (bytes: Uint8Array, at: number) => {
    const all = new Uint8Array(bytes.length + at + 16).fill(7);
    all.set(bytes, at);
    return all.subarray(at, at + bytes.length);
  };

  for (const at of [1, 4])
    it(`a DCD and a TRR read the same at offset ${at}, and leave their bytes as they are`, async () => {
      const dcd = inside(createDcdData(), at);
      const before = dcd.slice();
      const read = await parseDcd(dcd).run();
      if (read.isError) throw new Error(read.message);
      const alone = await parseDcd(createDcdData()).run();
      if (alone.isError) throw new Error(alone.message);
      expect(read.result).toEqual(alone.result);
      expect(dcd).toEqual(before);

      // the header (13 bytes of version, no velocities), the time, the box, two atoms
      const w = new DataView(new ArrayBuffer(8 + 4 + 52 + 8 + 36 + 24));
      const ints = [1993, 13, 0, 0, 0, 36, 0, 0, 0, 0, 24, 0, 0, 2, 0, 0];
      ints.forEach((v, i) => w.setInt32(i * 4, v));
      [1, 2, 3, 4, 5, 6].forEach((v, i) => w.setFloat32(108 + i * 4, v / 10));
      const trr = inside(new Uint8Array(w.buffer), at);
      const same = trr.slice();
      const frames = await parseTrr(trr).run();
      if (frames.isError) throw new Error(frames.message);
      const { x, y, z } = frames.result.frames[0];
      expect([...x, ...y, ...z].map((v) => Math.round(v))).toEqual([1, 4, 2, 5, 3, 6]);
      expect(trr).toEqual(same);
    });
});
