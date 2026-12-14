/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { FileHandle } from '../../common/file-handle.js';
import { SimpleBuffer } from '../../common/simple-buffer.js';
import * as CCP4 from '../ccp4/parser.js';

/** A 1 x 2 x 3 map; `write` sets its value `i` in the mode's own type */
function createCcp4Data(
  mode = 0,
  littleEndian = false,
  valueByteSize = 1,
  write?: (dv: DataView, offset: number, i: number) => void,
) {
  const data = new Uint8Array(4 * 256 + 6 * valueByteSize);
  const dv = new DataView(data.buffer);

  dv.setInt8(52 * 4, 'M'.charCodeAt(0));
  dv.setInt8(52 * 4 + 1, 'A'.charCodeAt(0));
  dv.setInt8(52 * 4 + 2, 'P'.charCodeAt(0));
  dv.setInt8(52 * 4 + 3, ' '.charCodeAt(0));

  dv.setUint8(53 * 4, littleEndian ? 68 : 17);
  dv.setUint8(53 * 4 + 1, littleEndian ? 65 : 17);

  dv.setInt32(0 * 4, 1, littleEndian); // NC
  dv.setInt32(1 * 4, 2, littleEndian); // NR
  dv.setInt32(2 * 4, 3, littleEndian); // NS

  dv.setInt32(3 * 4, mode, littleEndian); // MODE

  if (write) for (let i = 0; i < 6; i++) write(dv, 4 * 256 + i * valueByteSize, i);

  return data;
}

describe('ccp4 reader', () => {
  it('basic', async () => {
    const data = createCcp4Data();
    const parsed = await CCP4.parse(data, 'test.ccp4').run();

    if (parsed.isError) {
      throw new Error(parsed.message);
    }

    const ccp4File = parsed.result;
    const { header } = ccp4File;

    expect(header.NC).toBe(1);
    expect(header.NR).toBe(2);
    expect(header.NS).toBe(3);
  });

  for (const littleEndian of [true, false]) {
    const order = littleEndian ? 'little' : 'big';

    it(`reads mode 6 as unsigned 16-bit values, ${order} endian`, async () => {
      const values = [0, 1, 258, 32767, 32768, 65535];
      const data = createCcp4Data(6, littleEndian, 2, (dv, o, i) => dv.setUint16(o, values[i], littleEndian));
      const parsed = await CCP4.parse(data, 'test.mrc').run();
      if (parsed.isError) throw new Error(parsed.message);
      expect(parsed.result.values).toEqual(Uint16Array.from(values));
    });

    it(`reads mode 2 as 32-bit floats, ${order} endian`, async () => {
      const values = [0, 1.5, -2.25, 1e-3, 1e6, -7];
      const data = createCcp4Data(2, littleEndian, 4, (dv, o, i) => dv.setFloat32(o, values[i], littleEndian));
      const parsed = await CCP4.parse(data, 'test.mrc').run();
      if (parsed.isError) throw new Error(parsed.message);
      expect(parsed.result.values).toEqual(Float32Array.from(values));
    });
  }

  it.each([
    [3, 'mode 3 unsupported, complex 16-bit integers'],
    [4, 'mode 4 unsupported, complex 32-bit reals'],
    [16, 'mode 16 unsupported, unsigned char * 3 (for rgb data, non-standard)'],
    [5, "unknown mode '5'"],
  ])('refuses mode %i by its own message', async (mode, message) => {
    const parsed = await CCP4.parse(createCcp4Data(mode), 'test.mrc').run();
    expect(parsed.isError && parsed.message).toBe(message);
  });

  /** A handle whose reads land a turn later, as a file's or a network's do */
  function deferred(data: Uint8Array, failFrom = Infinity): FileHandle {
    const file = FileHandle.fromBuffer(SimpleBuffer.fromUint8Array(data), 'deferred.mrc');
    return {
      ...file,
      readBuffer: async (position, ...rest) => {
        await new Promise((resolve) => setImmediate(resolve));
        if (position >= failFrom) throw new Error('read failed');
        return file.readBuffer(position, ...rest);
      },
    };
  }

  const floats = [0, 1.5, -2.25, 4, 1e6, -7];
  const floatMap = createCcp4Data(2, true, 4, (dv, o, i) => dv.setFloat32(o, floats[i], true));

  it('returns the values of a handle whose reads are deferred', async () => {
    const parsed = await CCP4.parseFile(deferred(floatMap), floatMap.length).run();
    if (parsed.isError) throw new Error(parsed.message);
    expect(parsed.result.values).toEqual(Float32Array.from(floats));
  });

  it('gives an error where the read of the values fails', async () => {
    const parsed = await CCP4.parseFile(deferred(floatMap, 1024), floatMap.length).run();
    expect(parsed.isError && parsed.message).toBe('read failed');
  });
});
