/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { CborSimple, CborTag, type CborTagEncoder, encodeCbor } from '../encode.js';

const hex = (bytes: Uint8Array) => Array.from(bytes, (b) => b.toString(16).padStart(2, '0')).join('');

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
