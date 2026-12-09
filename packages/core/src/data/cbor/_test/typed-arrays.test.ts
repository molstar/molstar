/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { CborError, decodeCbor } from '../decode.js';
import { CborTag, encodeCbor } from '../encode.js';
import { CborRefusedTypedArrayTags, cborColumnDecoder, cborColumnEncoder } from '../typed-arrays.js';

const hex = (bytes: Uint8Array) => Buffer.from(bytes).toString('hex');
const bytes = (h: string) => Uint8Array.from(Buffer.from(h, 'hex'));
const read = (h: string) => decodeCbor(bytes(h), { tags: cborColumnDecoder });
const write = (v: unknown) => hex(encodeCbor(v, { tags: cborColumnEncoder }));

function tagError(h: string) {
  try {
    read(h);
  } catch (e) {
    expect(e).toBeInstanceOf(CborError);
    return { kind: (e as CborError).kind, offset: (e as CborError).offset };
  }
  throw new Error(`${h} decoded`);
}

/** Each written type: the array, its tag's head and the little-endian payload. */
const Written: [ArrayLike<number> & ArrayBufferView, string, string][] = [
  [Uint8Array.of(1, 255), 'd840', '4201ff'],
  [Int8Array.of(-1, 2), 'd848', '42ff02'],
  [Uint16Array.of(0x0102, 0xffff), 'd845', '440201ffff'],
  [Int16Array.of(-2, 3), 'd84d', '44feff0300'],
  [Uint32Array.of(0x01020304), 'd846', '4404030201'],
  [Int32Array.of(-1), 'd84e', '44ffffffff'],
  [Float32Array.of(1.5), 'd855', '440000c03f'],
  [Float64Array.of(-2), 'd856', '4800000000000000c0'],
];

describe('the typed-array tags', () => {
  it('writes and reads each little-endian tag', () => {
    for (const [array, head, payload] of Written) {
      const name = array.constructor.name;
      expect(write(array), name).toBe(head + payload);
      const back = read(head + payload) as typeof array;
      expect(back.constructor, name).toBe(array.constructor);
      expect(Array.from(back), name).toEqual(Array.from(array));
    }
  });

  it('reads each big-endian tag with a swap', () => {
    const cases: [string, ArrayLike<number>][] = [
      ['d841440102ffff', Uint16Array.of(0x0102, 0xffff)],
      ['d8424401020304', Uint32Array.of(0x01020304)],
      ['d84944fffe0003', Int16Array.of(-2, 3)],
      ['d84a44fffffffe', Int32Array.of(-2)],
      ['d851443fc00000', Float32Array.of(1.5)],
      ['d85248c000000000000000', Float64Array.of(-2)],
    ];
    for (const [h, expected] of cases) {
      const back = read(h) as typeof expected;
      expect(back.constructor, h).toBe(expected.constructor);
      expect(Array.from(back), h).toEqual(Array.from(expected));
    }
  });

  it('reads uint8-clamped (68) as uint8', () => {
    const back = read('d844420102');
    expect(back).toBeInstanceOf(Uint8Array);
    expect(Array.from(back as Uint8Array)).toEqual([1, 2]);
  });

  it('refuses the 64-bit, float16 and float128 tags, each a tag error at the tag', () => {
    expect([...CborRefusedTypedArrayTags.keys()].sort()).toEqual([67, 71, 75, 79, 80, 83, 84, 87]);
    for (const tag of CborRefusedTypedArrayTags.keys()) {
      const h = `81d8${tag.toString(16)}5000000000000000000000000000000000`;
      expect(tagError(h), String(tag)).toEqual({ kind: 'tag', offset: 1 });
    }
  });

  it('refuses a payload that does not divide into elements, or a content that is no byte string', () => {
    expect(tagError('d84543010203')).toEqual({ kind: 'tag', offset: 0 });
    expect(tagError('d84e8101')).toEqual({ kind: 'tag', offset: 0 });
  });

  it('leaves other tags to the decoder, and other values to the encoder', () => {
    expect(read('d84c4101')).toEqual(new CborTag(76, Uint8Array.of(1)));
    expect(read('c1186f')).toEqual(new CborTag(1, 111));
    expect(write({ a: [1, 'x'] })).toBe(hex(encodeCbor({ a: [1, 'x'] })));
    expect(() => write(new Uint8ClampedArray(1))).toThrow(/Uint8ClampedArray/);
    expect(() => write(new BigInt64Array(1))).toThrow(/BigInt64Array/);
  });

  it('writes the bytes of a view where they lie, not its whole buffer', () => {
    const host = Float32Array.of(1, 2, 3, 4);
    expect(write(host.subarray(1, 3))).toBe('d85548' + '00000040' + '00004040');
  });

  it('reads at every alignment 0-7: a view where aligned, else a copy, equal values', () => {
    const columns = [
      Uint8Array.of(1, 2, 3),
      Int8Array.of(-1, 2),
      Uint16Array.of(1, 65535),
      Int16Array.of(-1, 2),
      Uint32Array.of(1, 2 ** 32 - 1),
      Int32Array.of(-1, 2),
      Float32Array.of(0.5, Number.NaN, -Infinity),
      Float64Array.of(0.1, -0, Number.MAX_VALUE),
    ];
    for (const column of columns) {
      const encoded = encodeCbor(column, { tags: cborColumnEncoder });
      // past the tag's head and the byte string's
      const payloadAt = encoded.length - column.byteLength;
      const size = column.BYTES_PER_ELEMENT;
      // a Node Buffer host too, whose `slice` is a view, not a copy
      for (let shift = 0; shift < 16; shift++) {
        const host = shift < 8 ? new Uint8Array(encoded.length + 8) : Buffer.alloc(encoded.length + 8);
        host.set(encoded, shift % 8);
        const input = host.subarray(shift % 8, (shift % 8) + encoded.length);
        const before = input.slice();
        const back = decodeCbor(input, { tags: cborColumnDecoder }) as typeof column;
        const name = `${column.constructor.name} at ${shift % 8}${shift < 8 ? '' : ' in a Buffer'}`;
        expect(back.constructor, name).toBe(column.constructor);
        expect(Array.from(back), name).toEqual(Array.from(column));
        const aligned = (host.byteOffset + (shift % 8) + payloadAt) % size === 0;
        expect(back.buffer === host.buffer, name).toBe(aligned);
        if (aligned) expect(back.byteOffset, name).toBe(host.byteOffset + (shift % 8) + payloadAt);
        expect(input, name).toEqual(before);
      }
    }
  });

  it('round-trips columns inside plain values, an indefinite byte string as content too', () => {
    const v = { x: Float32Array.of(1, 2), codes: [Int32Array.of(0, -1), 'a'], bytes: Uint8Array.of(9) };
    expect(decodeCbor(encodeCbor(v, { tags: cborColumnEncoder }), { tags: cborColumnDecoder })).toEqual(v);
    const back = read('d8455f4101410240ff') as Uint16Array;
    expect(Array.from(back)).toEqual([0x0201]);
  });
});
