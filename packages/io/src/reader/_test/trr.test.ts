/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { parseTrr } from '../trr/parser.js';
import { concat } from './xtc-file.js';

/** Where the fields of a record are, in bytes from its start: the sizes of its blocks from `inputs` on. */
const Offset = { magic: 0, version: 8, inputs: 24, box: 32, virial: 36, x: 52, v: 56, natoms: 64 };

/** A record of two atoms in single precision: a box of 1 nm, positions, velocities. */
function record(time: number) {
  const dv = new DataView(new ArrayBuffer(24 + 52 + 8 + 36 + 24 + 24));
  [1993, 13, 12].forEach((v, i) => dv.setInt32(i * 4, v));
  [...'GMX_trn_file'].forEach((c, i) => dv.setUint8(12 + i, c.charCodeAt(0)));
  // ir, e, box, vir, pres, top, sym, x, v, f, natoms, step, nre
  [0, 0, 36, 0, 0, 0, 0, 24, 24, 0, 2, 0, 0].forEach((v, i) => dv.setInt32(24 + i * 4, v));
  dv.setFloat32(76, time);
  for (const i of [0, 4, 8]) dv.setFloat32(84 + i * 4, 1);
  for (let i = 0; i < 12; i++) dv.setFloat32(120 + i * 4, i);
  return new Uint8Array(dv.buffer);
}

function withInt(bytes: Uint8Array, offset: number, value: number) {
  const changed = bytes.slice();
  new DataView(changed.buffer).setInt32(offset, value);
  return changed;
}

async function errorOf(data: Uint8Array) {
  const r = await parseTrr(data).run();
  return r.isError ? r.message : 'no error';
}

describe('trr: what is not a whole record', () => {
  it('leaves out a last record cut at any byte, with a warning', async () => {
    const whole = await parseTrr(record(1)).run();
    if (whole.isError) throw new Error(whole.message);
    expect(whole.result.times).toEqual([1]);
    expect(Array.from(whole.result.frames[0].x)).toEqual([0, 30]);
    expect(whole.warnings).toEqual([]);
    const two = concat([record(1), record(2)]);
    for (let end = two.length / 2 + 1; end < two.length; end++) {
      const r = await parseTrr(two.subarray(0, end)).run();
      if (r.isError) throw new Error(r.message);
      expect(r.result).toEqual(whole.result);
      expect(r.warnings).toEqual(['The file ends inside record 2, which is left out.']);
    }
  });

  it('fails on a first record cut at any byte', async () => {
    const bytes = record(1);
    for (let end = 0; end < bytes.length; end++) {
      expect(await errorOf(bytes.subarray(0, end))).toContain('record 1 (at byte 0): the file ends inside it');
    }
  });

  const bad: [string, number, number, string][] = [
    ['another magic number', Offset.magic, 1995, 'magic number is 1995'],
    ['a negative version length', Offset.version, -12, 'version'],
    ['a block a TRR does not have', Offset.inputs, 4, 'blocks'],
    ['a box of another size', Offset.box, 40, 'precision'],
    ['a negative virial', Offset.virial, -36, 'matrix'],
    ['a negative size of the positions', Offset.x, -24, 'for 2 atoms'],
    ['velocities of fewer atoms', Offset.v, 12, 'for 2 atoms'],
    ['a negative atom count', Offset.natoms, -2, 'atom count is -2'],
  ];
  for (const [name, offset, value, message] of bad) {
    it(`fails on ${name}, in the first record or a later one`, async () => {
      const frame = withInt(record(1), offset, value);
      expect(await errorOf(concat([frame, record(2)]))).toContain('record 1 (at byte 0): ');
      const later = await errorOf(concat([record(0), frame, record(2)]));
      expect(later).toContain(`record 2 (at byte ${frame.length}): `);
      expect(later).toContain(message);
    });
  }
});
