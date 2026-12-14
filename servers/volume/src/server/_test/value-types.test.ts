/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import fs from 'node:fs';
import os from 'node:os';
import path from 'node:path';
import { afterEach, beforeEach, expect, it, vi } from 'vitest';
import { CIF } from '@molstar/io/reader/cif';
import { pack } from '../../pack/main.js';
import { execute } from '../query/execute.js';
import { getSchema } from '../web-schema.js';

const N = 8;

/** A little endian mode 6 map of N^3 samples, each its index by `step` */
function mode6Map(step: number) {
  const data = new Uint8Array(1024 + 2 * N ** 3);
  const dv = new DataView(data.buffer);
  for (const word of [0, 1, 2, 7, 8, 9]) dv.setInt32(word * 4, N, true); // extent, grid
  dv.setInt32(3 * 4, 6, true); // MODE
  for (const i of [0, 1, 2]) {
    dv.setFloat32((10 + i) * 4, N, true); // cell lengths
    dv.setFloat32((13 + i) * 4, 90, true); // cell angles
    dv.setInt32((16 + i) * 4, i + 1, true); // MAPC, MAPR, MAPS
  }
  dv.setInt32(22 * 4, 1, true); // ISPG
  data.set([77, 65, 80, 32, 68, 65], 52 * 4); // 'MAP ', little endian
  for (let i = 0; i < N ** 3; i++) dv.setUint16(1024 + 2 * i, i * step, true);
  return data;
}

let folder: string;

beforeEach(() => {
  folder = fs.mkdtempSync(path.join(os.tmpdir(), 'molstar-volume-server-'));
  vi.spyOn(process.stdout, 'write').mockReturnValue(true);
  vi.spyOn(console, 'log').mockReturnValue(undefined);
});

afterEach(() => {
  vi.restoreAllMocks();
  fs.rmSync(folder, { recursive: true, force: true });
});

it('packs unsigned 16-bit values and answers a query with them', async () => {
  const source = path.join(folder, 'map.mrc');
  const packed = path.join(folder, 'map.mdb');
  fs.writeFileSync(source, mode6Map(128));
  await pack([{ name: 'em', filename: source }], 4, false, packed, 'ccp4');

  const chunks: Uint8Array[] = [];
  const ok = await execute(
    {
      sourceFilename: packed,
      sourceId: 'em/map',
      asBinary: true,
      box: { kind: 'Cell' },
      detail: 0,
      forcedSamplingLevel: 1,
    },
    () => ({
      writeBinary: (data) => !!chunks.push(data.slice()),
      writeString: () => true,
      end: () => {},
    }),
  );
  expect(ok).toBe(true);

  const parsed = await CIF.parseBinary(new Uint8Array(Buffer.concat(chunks))).run();
  if (parsed.isError) throw new Error(parsed.message);
  const { volume_data_3d: data, volume_data_3d_info: info } = CIF.schema.densityServer(parsed.result.blocks[1]);

  const max = (N ** 3 - 1) * 128;
  expect(info.max_source.value(0)).toBe(max);
  const values = data.values.toArray();
  expect(values.length).toBe(N ** 3);
  // the answer is quantized in 255 steps of the range
  for (let i = 0; i < values.length; i++) expect(Math.abs(values[i] - i * 128)).toBeLessThanOrEqual(max / 254);
});

it('names every value type of a header in the API schema', () => {
  const { valueType } = getSchema().components.schemas.info.properties;
  expect([...valueType.enum].sort()).toEqual(['float32', 'int16', 'int8', 'uint16']);
});
