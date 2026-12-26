/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { parseMtz } from '../mtz/parser.js';

/** An MTZ of two reflections of four columns. */
function createMtz() {
  const values = [1, 2, 3, 10.5, 4, 5, 6, 20.5];
  const records = [
    'VERS MTZ:V1.1',
    'NCOL 4 2 0',
    'CELL 10 20 30 90 90 90',
    "SYMINF 1 1 P 1 'P 1' PG1",
    ...['H', 'K', 'L', 'F'].map((l, i) => `COLUMN ${l} ${i < 3 ? 'H' : 'F'} 0 30 1`),
    'END',
  ];
  const out = new Uint8Array(80 + values.length * 4 + records.length * 80).fill(32);
  const dv = new DataView(out.buffer);
  out.set(new TextEncoder().encode('MTZ '));
  dv.setInt32(4, 20 + values.length + 1, true);
  out.set([0x44, 0x41], 8);
  values.forEach((v, i) => dv.setFloat32(80 + i * 4, v, true));
  records.forEach((r, i) => out.set(new TextEncoder().encode(r), 80 + values.length * 4 + i * 80));
  return { bytes: out, values };
}

describe('mtz reader', () => {
  it('reads a file at any offset of a larger buffer (one inside an archive)', async () => {
    const { bytes, values } = createMtz();
    for (const at of [0, 1, 2, 3, 4]) {
      const all = new Uint8Array(bytes.length + at);
      all.set(bytes, at);
      const read = await parseMtz(all.subarray(at), 'm').run();
      if (read.isError) throw new Error(`at ${at}: ${read.message}`);
      expect(read.result.header).toMatchObject({ nColumns: 4, nReflections: 2, cell: [10, 20, 30, 90, 90, 90] });
      expect([...read.result.data]).toEqual(values);
    }
  });
});
