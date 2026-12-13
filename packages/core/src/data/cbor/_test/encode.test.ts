/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { CborAligned, CborSimple, CborTag, type CborTagEncoder, encodeCbor } from '../encode.js';

const hex = (bytes: Uint8Array) => Array.from(bytes, (b) => b.toString(16).padStart(2, '0')).join('');

/**
 * The self-describe tags an aligned value of 16 bytes needs at each starting offset modulo 8, by element size, counted
 * by hand: its bytes start past its tag's head (2 bytes) and the byte string's (1), at `start + 3 + 3k`, the fewest k
 * that make it a multiple of the size.
 */
const Padding: Record<number, readonly number[]> = {
  1: [0, 0, 0, 0, 0, 0, 0, 0],
  2: [1, 0, 1, 0, 1, 0, 1, 0],
  4: [3, 0, 1, 2, 3, 0, 1, 2],
  8: [7, 4, 1, 6, 3, 0, 5, 2],
};

/** `[text of length n, value]` as bytes: the array's head, the text's, its n bytes; the value starts at 2 + n. */
const afterText = (n: number) => [0x82, 0x60 + n, ...new Array(n).fill(0x61)];
/** An aligned value of 16 bytes under a one-byte tag at `start`: its padding, the tag's head, the string's, the bytes. */
const alignedAt = (start: number, size: number, tag: number, payload: Uint8Array) => [
  ...new Array(Padding[size][start % 8]).fill([0xd9, 0xd9, 0xf7]).flat(),
  0xd8,
  tag,
  0x50,
  ...payload,
];

/** RFC 8949 Appendix A's examples that the encoder's choices write as the RFC does. */
const AppendixA: [unknown, string][] = [
  [0, '00'],
  [1, '01'],
  [10, '0a'],
  [23, '17'],
  [24, '1818'],
  [25, '1819'],
  [100, '1864'],
  [1000, '1903e8'],
  [1000000, '1a000f4240'],
  [1000000000000, '1b000000e8d4a51000'],
  [18446744073709551616n, 'c249010000000000000000'],
  [-18446744073709551617n, 'c349010000000000000000'],
  [-1, '20'],
  [-10, '29'],
  [-100, '3863'],
  [-1000, '3903e7'],
  [-0, 'f98000'],
  [1.1, 'fb3ff199999999999a'],
  [1.0e300, 'fb7e37e43c8800759c'],
  [-4.1, 'fbc010666666666666'],
  [Infinity, 'f97c00'],
  [Number.NaN, 'f97e00'],
  [-Infinity, 'f9fc00'],
  [false, 'f4'],
  [true, 'f5'],
  [null, 'f6'],
  [undefined, 'f7'],
  [new CborSimple(16), 'f0'],
  [new CborSimple(255), 'f8ff'],
  [new CborTag(0, '2013-03-21T20:04:00Z'), 'c074323031332d30332d32315432303a30343a30305a'],
  [new CborTag(1, 1363896240), 'c11a514b67b0'],
  [new CborTag(1, 1363896240.5), 'c1fb41d452d9ec200000'],
  [new CborTag(23, Uint8Array.of(1, 2, 3, 4)), 'd74401020304'],
  [new CborTag(24, Uint8Array.of(0x64, 0x49, 0x45, 0x54, 0x46)), 'd818456449455446'],
  [new CborTag(32, 'http://www.example.com'), 'd82076687474703a2f2f7777772e6578616d706c652e636f6d'],
  [new Uint8Array(0), '40'],
  [Uint8Array.of(1, 2, 3, 4), '4401020304'],
  ['', '60'],
  ['a', '6161'],
  ['IETF', '6449455446'],
  ['"\\', '62225c'],
  ['ü', '62c3bc'],
  ['水', '63e6b0b4'],
  ['𐅑', '64f0908591'],
  [[], '80'],
  [[1, 2, 3], '83010203'],
  [[1, [2, 3], [4, 5]], '8301820203820405'],
  [Array.from({ length: 25 }, (_, i) => i + 1), '98190102030405060708090a0b0c0d0e0f101112131415161718181819'],
  [{}, 'a0'],
  [{ a: 1, b: [2, 3] }, 'a26161016162820203'],
  [['a', { b: 'c' }], '826161a161626163'],
  [{ a: 'A', b: 'B', c: 'C', d: 'D', e: 'E' }, 'a56161614161626142616361436164614461656145'],
];

describe('encodeCbor', () => {
  it("writes RFC 8949 Appendix A's examples byte for byte", () => {
    for (const [value, expected] of AppendixA) expect(hex(encodeCbor(value)), String(expected)).toBe(expected);
  });

  it('writes an integer in the fewest bytes at every boundary, both signs', () => {
    const cases: [number, string][] = [
      [255, '18ff'],
      [256, '190100'],
      [65535, '19ffff'],
      [65536, '1a00010000'],
      [2 ** 32 - 1, '1affffffff'],
      [2 ** 32, '1b0000000100000000'],
      [Number.MAX_SAFE_INTEGER, '1b001fffffffffffff'],
      [-24, '37'],
      [-25, '3818'],
      [-256, '38ff'],
      [-257, '390100'],
      [-(2 ** 32), '3affffffff'],
      [-(2 ** 32) - 1, '3b0000000100000000'],
      [Number.MIN_SAFE_INTEGER, '3b001ffffffffffffe'],
    ];
    for (const [value, expected] of cases) expect(hex(encodeCbor(value)), String(value)).toBe(expected);
  });

  it('writes a number past the safe integers and every fraction as a float64, every NaN as f97e00', () => {
    expect(hex(encodeCbor(2 ** 53))).toBe('fb4340000000000000');
    expect(hex(encodeCbor(0.5))).toBe('fb3fe0000000000000');
    const payloadNaN = new Float64Array(new BigUint64Array([0x7ff8000000000001n]).buffer)[0];
    expect(hex(encodeCbor(payloadNaN))).toBe('f97e00');
  });

  it('writes a bigint as a bignum always, small or zero', () => {
    expect(hex(encodeCbor(5n))).toBe('c24105');
    expect(hex(encodeCbor(0n))).toBe('c240');
    expect(hex(encodeCbor(-1n))).toBe('c340');
    expect(hex(encodeCbor(-256n))).toBe('c341ff');
    expect(hex(encodeCbor(256n))).toBe('c2420100');
  });

  it('writes a map of the defined keys in insertion order', () => {
    expect(hex(encodeCbor({ b: 1, a: 2, gone: undefined }))).toBe('a2616201616102');
    expect(hex(encodeCbor([undefined]))).toBe('81f7');
    // in JS's own key order: integer-like keys first, ascending, then insertion order
    expect(hex(encodeCbor({ b: 1, 2: 2, 1: 3 }))).toBe('a3613103613202616201');
  });

  it('writes the lengths of long strings, arrays and maps', () => {
    const s = 'x'.repeat(300);
    expect(hex(encodeCbor(s).subarray(0, 3))).toBe('79012c');
    expect(encodeCbor(s).length).toBe(303);
    expect(hex(encodeCbor(new Array(70000).fill(0)).subarray(0, 5))).toBe('9a00011170');
    const map: Record<string, number> = {};
    for (let i = 0; i < 24; i++) map[`k${i}`] = i;
    expect(hex(encodeCbor(map).subarray(0, 2))).toBe('b818');
  });

  it('refuses a lone surrogate, in a value and in a key', () => {
    expect(() => encodeCbor('a\ud800')).toThrow(/lone surrogate/);
    expect(() => encodeCbor({ '\udc00': 1 })).toThrow(/lone surrogate/);
  });

  it('refuses what it cannot write: a symbol, a function, a typed array or a Map without a hook, a bad tag or simple', () => {
    expect(() => encodeCbor(Symbol('s'))).toThrow();
    expect(() => encodeCbor(() => 1)).toThrow();
    expect(() => encodeCbor(new Float32Array(1))).toThrow(/Float32Array/);
    expect(() => encodeCbor(new Map())).toThrow(/Map/);
    expect(() => encodeCbor(new CborTag(-1, 0))).toThrow(/tag/);
    expect(() => encodeCbor(new CborTag(1.5, 0))).toThrow(/tag/);
    for (const v of [24, 31, 256, -1]) expect(() => encodeCbor(new CborSimple(v)), String(v)).toThrow(/simple/);
  });

  it('writes plain objects only as maps: a class instance, a Date or a RegExp needs the hook', () => {
    class Point {
      x = 1;
    }
    for (const v of [new Point(), new Date(0), /a/, new URL('http://a.b/')])
      expect(() => encodeCbor({ v }), v.constructor.name).toThrow(v.constructor.name);
    expect(hex(encodeCbor(Object.assign(Object.create(null), { a: 1 })))).toBe('a1616101');
    const tags: CborTagEncoder = (v) => (v instanceof Date ? new CborTag(1, v.getTime() / 1000) : undefined);
    expect(hex(encodeCbor(new Date(1363896240000), { tags }))).toBe('c11a514b67b0');
  });

  it('refuses a cyclic value with an error that says so; a shared one is written twice', () => {
    const a: unknown[] = [1];
    a.push(a);
    const o: Record<string, unknown> = {};
    o.self = { o };
    expect(() => encodeCbor(a)).toThrow(/cycl/);
    expect(() => encodeCbor(o)).toThrow(/cycl/);
    const shared = [1];
    expect(hex(encodeCbor([shared, shared]))).toBe('8281018101');
  });

  it('starts with the self-describe tag when asked', () => {
    expect(hex(encodeCbor(1, { selfDescribe: true }))).toBe('d9d9f701');
    expect(hex(encodeCbor({}, { selfDescribe: true }))).toBe('d9d9f7a0');
  });

  describe('an aligned value', () => {
    const payload = Uint8Array.from({ length: 16 }, (_, i) => i);

    it('is padded by the fewest self-describe tags at every starting residue 0-7, for every element size', () => {
      for (const size of [1, 2, 4, 8])
        for (let n = 0; n < 8; n++) {
          const expected = [...afterText(n), ...alignedAt(2 + n, size, 85, payload)];
          const encoded = encodeCbor(['a'.repeat(n), new CborAligned(85, payload, size)]);
          expect(hex(encoded), `size ${size} at ${2 + n}`).toBe(hex(Uint8Array.from(expected)));
          expect((expected.length - 16) % size, `size ${size} at ${2 + n}`).toBe(0);
        }
    });

    it('counts the self-describe prefix in its offset', () => {
      for (let n = 0; n < 8; n++) {
        const expected = [0xd9, 0xd9, 0xf7, ...afterText(n), ...alignedAt(5 + n, 8, 86, payload)];
        const encoded = encodeCbor(['a'.repeat(n), new CborAligned(86, payload, 8)], { selfDescribe: true });
        expect(hex(encoded), `at ${5 + n}`).toBe(hex(Uint8Array.from(expected)));
      }
    });

    it('is placed where it is written: one object at two offsets padded for each, inside a tag and a map too', () => {
      const v = new CborAligned(70, payload, 4);
      // v at 1 (k 0), 19 bytes; 'x' at 20, two; v again at 22 (k 1)
      const expected = [0x83, ...alignedAt(1, 4, 70, payload), 0x61, 0x78, ...alignedAt(22, 4, 70, payload)];
      expect(hex(encodeCbor([v, 'x', v]))).toBe(hex(Uint8Array.from(expected)));
      // a map { a: v } under tag 1000: the tag's head (3), the map's (1), the key (2): v at 6 (k 1)
      const tagged = [0xd9, 0x03, 0xe8, 0xa1, 0x61, 0x61, ...alignedAt(6, 4, 70, payload)];
      expect(hex(encodeCbor(new CborTag(1000, { a: v })))).toBe(hex(Uint8Array.from(tagged)));
    });

    it("as a hook's answer is placed at each place, not once per object", () => {
      const column = Uint8Array.from(payload);
      const tags: CborTagEncoder = (x) => (x === column ? new CborAligned(86, column, 8) : undefined);
      // the column at 1 (k 4), then at 1 + 12 + 3 + 16 = 32 (k 7)
      const expected = [0x82, ...alignedAt(1, 8, 86, payload), ...alignedAt(32, 8, 86, payload)];
      expect(hex(encodeCbor([column, column], { tags }))).toBe(hex(Uint8Array.from(expected)));
    });

    it('refuses an alignment other than 1, 2, 4 or 8', () => {
      for (const a of [0, 3, 16, 1.5]) expect(() => new CborAligned(64, payload, a), String(a)).toThrow(/alignment/);
    });
  });

  describe('the tag hook', () => {
    it('is asked before the byte string; a Uint8Array content is its byte string, not asked again', () => {
      let asked = 0;
      const tags: CborTagEncoder = (v) => {
        asked++;
        return v instanceof Uint8Array ? new CborTag(64, v) : undefined;
      };
      expect(hex(encodeCbor(Uint8Array.of(1, 2), { tags }))).toBe('d840420102');
      // asked once per object, not once per pass
      expect(asked).toBe(1);
      expect(hex(encodeCbor(Uint8Array.of(1, 2)))).toBe('420102');
      expect(hex(encodeCbor(Uint8Array.of(1, 2), { tags: () => undefined }))).toBe('420102');
    });

    it('encodes a content that is not bytes as any value, asking the hook inside it', () => {
      class Pair {
        constructor(
          readonly a: unknown,
          readonly b: unknown,
        ) {}
      }
      const tags: CborTagEncoder = (v) => (v instanceof Pair ? new CborTag(1000, [v.a, v.b]) : undefined);
      const value = new Pair(1, new Pair('x', null));
      expect(hex(encodeCbor([value], { tags }))).toBe('81d903e88201d903e8826178f6');
    });

    it('writes the bytes of a view, not of its whole buffer', () => {
      const host = Uint8Array.of(9, 9, 1, 2, 3, 9);
      expect(hex(encodeCbor(host.subarray(2, 5)))).toBe('43010203');
    });
  });
});
