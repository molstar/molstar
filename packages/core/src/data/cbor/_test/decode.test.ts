/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { itWithin } from '@molstar/test-harness/timing';
import { describe, expect, it, vi } from 'vitest';
import { CborError, type CborErrorKind, type CborTagDecoder, decodeCbor } from '../decode.js';
import { CborSimple, CborTag, encodeCbor } from '../encode.js';
import { cborColumnDecoder, cborColumnEncoder } from '../typed-arrays.js';

const bytes = (hex: string) => Uint8Array.from(hex.match(/../g) ?? [], (h) => parseInt(h, 16));
const decode = (hex: string, tags?: CborTagDecoder) => decodeCbor(bytes(hex), { tags });

/** The error `decodeCbor` throws for `hex`: its kind and offset. */
function errorOf(hex: string, options?: Parameters<typeof decodeCbor>[1]): { kind: CborErrorKind; offset: number } {
  try {
    decodeCbor(bytes(hex), options);
  } catch (e) {
    if (!(e instanceof CborError)) throw e;
    return { kind: e.kind, offset: e.offset };
  }
  throw new Error(`${hex} decoded`);
}

/** RFC 8949 Appendix A, every example that a JS value states (the diagnostic-only ones are below). */
const AppendixA: [string, unknown][] = [
  ['00', 0],
  ['01', 1],
  ['0a', 10],
  ['17', 23],
  ['1818', 24],
  ['1819', 25],
  ['1864', 100],
  ['1903e8', 1000],
  ['1a000f4240', 1000000],
  ['1b000000e8d4a51000', 1000000000000],
  ['1bffffffffffffffff', 18446744073709551615n],
  ['c249010000000000000000', 18446744073709551616n],
  ['3bffffffffffffffff', -18446744073709551616n],
  ['c349010000000000000000', -18446744073709551617n],
  ['20', -1],
  ['29', -10],
  ['3863', -100],
  ['3903e7', -1000],
  ['f90000', 0],
  ['f98000', -0],
  ['f93c00', 1],
  ['fb3ff199999999999a', 1.1],
  ['f93e00', 1.5],
  ['f97bff', 65504],
  ['fa47c35000', 100000],
  ['fa7f7fffff', 3.4028234663852886e38],
  ['fb7e37e43c8800759c', 1.0e300],
  ['f90001', 5.960464477539063e-8],
  ['f90400', 0.00006103515625],
  ['f9c400', -4],
  ['fbc010666666666666', -4.1],
  ['f97c00', Infinity],
  ['f97e00', Number.NaN],
  ['f9fc00', -Infinity],
  ['fa7f800000', Infinity],
  ['fa7fc00000', Number.NaN],
  ['faff800000', -Infinity],
  ['fb7ff0000000000000', Infinity],
  ['fb7ff8000000000000', Number.NaN],
  ['fbfff0000000000000', -Infinity],
  ['f4', false],
  ['f5', true],
  ['f6', null],
  ['f7', undefined],
  ['f0', new CborSimple(16)],
  ['f8ff', new CborSimple(255)],
  ['c074323031332d30332d32315432303a30343a30305a', new CborTag(0, '2013-03-21T20:04:00Z')],
  ['c11a514b67b0', new CborTag(1, 1363896240)],
  ['c1fb41d452d9ec200000', new CborTag(1, 1363896240.5)],
  ['d74401020304', new CborTag(23, Uint8Array.of(1, 2, 3, 4))],
  ['d818456449455446', new CborTag(24, Uint8Array.of(0x64, 0x49, 0x45, 0x54, 0x46))],
  ['d82076687474703a2f2f7777772e6578616d706c652e636f6d', new CborTag(32, 'http://www.example.com')],
  ['40', new Uint8Array(0)],
  ['4401020304', Uint8Array.of(1, 2, 3, 4)],
  ['60', ''],
  ['6161', 'a'],
  ['6449455446', 'IETF'],
  ['62225c', '"\\'],
  ['62c3bc', 'ü'],
  ['63e6b0b4', '水'],
  ['64f0908591', '𐅑'],
  ['80', []],
  ['83010203', [1, 2, 3]],
  ['8301820203820405', [1, [2, 3], [4, 5]]],
  ['98190102030405060708090a0b0c0d0e0f101112131415161718181819', Array.from({ length: 25 }, (_, i) => i + 1)],
  ['a0', {}],
  ['a201020304', { 1: 2, 3: 4 }],
  ['a26161016162820203', { a: 1, b: [2, 3] }],
  ['826161a161626163', ['a', { b: 'c' }]],
  ['a56161614161626142616361436164614461656145', { a: 'A', b: 'B', c: 'C', d: 'D', e: 'E' }],
  ['5f42010243030405ff', Uint8Array.of(1, 2, 3, 4, 5)],
  ['7f657374726561646d696e67ff', 'streaming'],
  ['9fff', []],
  ['9f018202039f0405ffff', [1, [2, 3], [4, 5]]],
  ['9f01820203820405ff', [1, [2, 3], [4, 5]]],
  ['83018202039f0405ff', [1, [2, 3], [4, 5]]],
  ['83019f0203ff820405', [1, [2, 3], [4, 5]]],
  ['9f0102030405060708090a0b0c0d0e0f101112131415161718181819ff', Array.from({ length: 25 }, (_, i) => i + 1)],
  ['bf61610161629f0203ffff', { a: 1, b: [2, 3] }],
  ['826161bf61626163ff', ['a', { b: 'c' }]],
  ['bf6346756ef563416d7421ff', { Fun: true, Amt: -2 }],
];

describe('decodeCbor', () => {
  it('is the one entry: no parser state is exported, which an error would leave mid-item', async () => {
    const entry = await import('../index.js');
    expect(Object.keys(entry).filter((k) => /State|parseCbor/.test(k))).toEqual([]);
  });

  it("reads RFC 8949 Appendix A's examples", () => {
    for (const [hex, expected] of AppendixA) {
      const value = decode(hex);
      if (typeof expected === 'number') expect(Object.is(value, expected), `${hex}: ${String(value)}`).toBe(true);
      else expect(value, hex).toEqual(expected);
    }
  });

  it("reads what the encoder writes, Appendix A's undecodable-in-JS ones aside", () => {
    const v = { s: 'Abé☃🧬', n: [0, -1, 2 ** 40, -(2 ** 40), 0.5, -0, Number.NaN], b: Uint8Array.of(1), big: -5n };
    const back = decodeCbor(encodeCbor(v)) as typeof v;
    expect(back).toEqual(v);
    expect(Object.is(back.n[5], -0)).toBe(true);
  });

  it('reads an integer past ±2^53 as a bigint, a safe one as a number', () => {
    expect(decode('1b001fffffffffffff')).toBe(Number.MAX_SAFE_INTEGER);
    expect(decode('1b0020000000000000')).toBe(2n ** 53n);
    expect(decode('3b001ffffffffffffe')).toBe(Number.MIN_SAFE_INTEGER);
    expect(decode('3b001fffffffffffff')).toBe(-(2n ** 53n));
    expect(decode('c240')).toBe(0n);
    expect(decode('c35f4101ff')).toBe(-2n);
  });

  // linear in the bignum's bytes: built bytewise with shifts it was quadratic (400 KB: 15 s)
  itWithin('reads a 100 KB bignum, both signs', (within) => {
    const n = 100_000;
    const magnitude = Uint8Array.from({ length: n }, (_, i) => (i * 131 + 7) & 255);
    const digits = Buffer.from(magnitude).toString('hex');
    const head = Uint8Array.of(0x5a, 0, 0, 0, 0);
    new DataView(head.buffer).setUint32(1, n);
    for (const [tag, expected] of [
      [0xc2, BigInt(`0x${digits}`)],
      [0xc3, -1n - BigInt(`0x${digits}`)],
    ] as const) {
      const input = new Uint8Array(1 + head.length + n);
      input[0] = tag;
      input.set(head, 1);
      input.set(magnitude, 1 + head.length);
      expect(within(100, () => decodeCbor(input))).toBe(expected);
    }
  });

  it('passes over the empty chunks of an indefinite byte string without a view each', () => {
    const input = bytes(`5f${'40'.repeat(10_000)}420102${'40'.repeat(10_000)}ff`);
    const subarray = vi.spyOn(Uint8Array.prototype, 'subarray');
    expect(decodeCbor(input)).toEqual(Uint8Array.of(1, 2));
    expect(subarray.mock.calls.length).toBeLessThan(10);
    subarray.mockRestore();
  });

  it("turns the engine's own RangeError (a bignum or a string past its limit) into a syntax error at the item", () => {
    // a 2^30-bit bignum or a 2^29-char indefinite text would take the input that size: the engine's limit is stood in
    const real = BigInt;
    vi.stubGlobal(
      'BigInt',
      Object.assign((v: string) => {
        if (v.length > 4) throw new RangeError('Maximum BigInt size exceeded');
        return real(v);
      }, real),
    );
    try {
      expect(errorOf('8201c2430102ff')).toEqual({ kind: 'syntax', offset: 2 });
    } finally {
      vi.unstubAllGlobals();
    }
  });

  it('skips the self-describe tag, at the top and inside', () => {
    expect(decode('d9d9f7a0')).toEqual({});
    expect(decode('82d9d9f701d9d9f7d9d9f702')).toEqual([1, 2]);
  });

  it('reads a __proto__ key as an own key, and keeps a leading U+FEFF', () => {
    const v = decodeCbor(encodeCbor(JSON.parse('{"__proto__": {"hidden": 1}, "\\ufeffa": "\\ufeffb"}'))) as object;
    expect(Object.keys(v)).toEqual(['__proto__', '﻿a']);
    expect(Object.getPrototypeOf(v)).toBe(Object.prototype);
    expect((v as Record<string, string>)['﻿a']).toBe('﻿b');
  });

  it('reads a long text string strictly, multi-byte and ASCII', () => {
    for (const s of ['é'.repeat(100), 'a'.repeat(100), `${'a'.repeat(30)}🧬`])
      expect(decodeCbor(encodeCbor(s))).toBe(s);
  });

  describe('the tag hook', () => {
    it('gives a byte string content as a view into the input, and a CborTag a copy without a hook', () => {
      const input = bytes('d903e8420102');
      let seen: Uint8Array | undefined;
      decodeCbor(input, {
        tags: (t, c) => {
          seen = c as Uint8Array;
          return t;
        },
      });
      expect(seen!.buffer).toBe(input.buffer);
      expect(seen!.byteOffset).toBe(4);
      const tag = decodeCbor(input) as CborTag;
      expect(tag).toEqual(new CborTag(1000, Uint8Array.of(1, 2)));
      expect((tag.value as Uint8Array).buffer).not.toBe(input.buffer);
      // also from a Node Buffer, whose `slice` would be a view
      const fromBuffer = decodeCbor(Buffer.from(input)) as CborTag;
      expect(fromBuffer).toEqual(new CborTag(1000, Uint8Array.of(1, 2)));
      expect((fromBuffer.value as Uint8Array).byteLength).toBe((fromBuffer.value as Uint8Array).buffer.byteLength);
    });

    it('takes what the hook returns; undefined gives a CborTag; a throw is a tag error at the tag', () => {
      expect(decode('82d903e801f6', (t, c) => (t === 1000 ? `seen ${c}` : undefined))).toEqual(['seen 1', null]);
      expect(decode('d903e901', (t) => (t === 1000 ? 0 : undefined))).toEqual(new CborTag(1001, 1));
      const refuse: CborTagDecoder = (t) => {
        throw new Error(`no ${t}`);
      };
      expect(errorOf('8201d903e801', { tags: refuse })).toEqual({ kind: 'tag', offset: 2 });
      // nor asked for the tags it reads itself
      expect(decode('c24101', refuse)).toBe(1n);
    });

    it('reports a stack overflow in the hook as depth, any other throw of it as tag', () => {
      const overflow = (n: number): number => overflow(n + 1) + 1;
      expect(errorOf('d903e801', { tags: () => overflow(0) })).toEqual({ kind: 'depth', offset: 0 });
      const range: CborTagDecoder = () => new Uint8Array(-1);
      expect(errorOf('d903e801', { tags: range })).toEqual({ kind: 'tag', offset: 0 });
    });

    it('never writes the input and copies a plain byte string', () => {
      const input = encodeCbor({ a: Uint8Array.of(7, 8), t: new CborTag(99, Uint8Array.of(9)) });
      const before = input.slice();
      const v = decodeCbor(input) as { a: Uint8Array };
      v.a[0] = 0;
      expect(input).toEqual(before);
      expect(v.a.buffer.byteLength).toBe(2);
    });
  });

  describe('malformed input, each an error with its offset', () => {
    it('refuses a truncated item at every cut', () => {
      const whole = encodeCbor({ a: [1, 300, 70000, 2 ** 40, 1.5], s: 'hello world', b: Uint8Array.of(1, 2), n: -2n });
      for (let at = 0; at < whole.length; at++) {
        expect(errorOf(Buffer.from(whole.subarray(0, at)).toString('hex')).kind, `cut at ${at}`).toBe('syntax');
      }
      expect(errorOf('')).toEqual({ kind: 'syntax', offset: 0 });
      expect(errorOf('8201')).toEqual({ kind: 'syntax', offset: 0 });
      expect(errorOf('9f01')).toEqual({ kind: 'syntax', offset: 2 });
      // a length that the bytes left cannot hold, of each form
      for (const head of ['5a', '7a', '9a', 'ba'])
        expect(errorOf(`${head}ffffffff00`), head).toEqual({ kind: 'syntax', offset: 0 });
      expect(errorOf('5bffffffffffffffff')).toEqual({ kind: 'syntax', offset: 0 });
    });

    it('refuses text that is not UTF-8, at its string', () => {
      expect(errorOf('820162c328')).toEqual({ kind: 'syntax', offset: 2 });
      expect(errorOf('61ff')).toEqual({ kind: 'syntax', offset: 0 });
      // an encoded surrogate, an overlong form
      expect(errorOf('63eda080')).toEqual({ kind: 'syntax', offset: 0 });
      expect(errorOf('62c0af')).toEqual({ kind: 'syntax', offset: 0 });
      // a code point split over two chunks of an indefinite string
      expect(errorOf('7f61c361bcff')).toEqual({ kind: 'syntax', offset: 1 });
    });

    it('refuses the reserved additional information 28-30 of every major type', () => {
      for (let major = 0; major < 8; major++)
        for (let ai = 28; ai <= 30; ai++) {
          const hex = ((major << 5) | ai).toString(16).padStart(2, '0');
          expect(errorOf(`81${hex}`), hex).toEqual({ kind: 'syntax', offset: 1 });
        }
    });

    it('refuses a break outside an indefinite item, and indefinite integers and tags', () => {
      expect(errorOf('ff')).toEqual({ kind: 'syntax', offset: 0 });
      expect(errorOf('8201ff')).toEqual({ kind: 'syntax', offset: 2 });
      expect(errorOf('a1ff01')).toEqual({ kind: 'syntax', offset: 1 });
      // a map's break after a key and before its value
      expect(errorOf('bf6161ff')).toEqual({ kind: 'syntax', offset: 3 });
      for (const head of ['1f', '3f', 'df']) expect(errorOf(head), head).toEqual({ kind: 'syntax', offset: 0 });
    });

    it('refuses a chunk of another type in an indefinite string, and nested indefinite chunks', () => {
      expect(errorOf('5f6161ff')).toEqual({ kind: 'syntax', offset: 1 });
      expect(errorOf('7f4161ff')).toEqual({ kind: 'syntax', offset: 1 });
      expect(errorOf('5f5fffff')).toEqual({ kind: 'syntax', offset: 1 });
    });

    it('refuses a two-byte simple value under 32, and bytes after the item', () => {
      expect(errorOf('f818')).toEqual({ kind: 'syntax', offset: 0 });
      expect(errorOf('f81f')).toEqual({ kind: 'syntax', offset: 0 });
      expect(errorOf('0101')).toEqual({ kind: 'syntax', offset: 1 });
    });

    it('refuses a bignum over no byte string, a tag number past 2^53', () => {
      expect(errorOf('c201')).toEqual({ kind: 'tag', offset: 0 });
      expect(errorOf('dbffffffffffffffff01')).toEqual({ kind: 'tag', offset: 0 });
    });

    it('refuses a key by its head, before any tag hook runs on it', () => {
      let asked = 0;
      const tags: CborTagDecoder = () => {
        asked++;
        return 'k';
      };
      expect(errorOf('a1d903e8616101', { tags })).toEqual({ kind: 'key_type', offset: 1 });
      expect(asked).toBe(0);
      // nor is a key's array read
      expect(errorOf('a182010201')).toEqual({ kind: 'key_type', offset: 1 });
    });

    it('refuses a key given twice and a key that is not a string or an integer', () => {
      expect(errorOf('a2616101616102')).toEqual({ kind: 'duplicate_key', offset: 4 });
      expect(errorOf('a201020103')).toEqual({ kind: 'duplicate_key', offset: 3 });
      expect(errorOf('a1f93c0001')).toEqual({ kind: 'key_type', offset: 1 });
      expect(errorOf('a1410001')).toEqual({ kind: 'key_type', offset: 1 });
      expect(errorOf('a1c2410101')).toEqual({ kind: 'key_type', offset: 1 });
      expect(errorOf('a10102', { integerKeys: false })).toEqual({ kind: 'key_type', offset: 1 });
    });

    it('bounds the depth of arrays, maps and tags', () => {
      const deep = (head: string, n: number) => head.repeat(n) + '00';
      expect(decodeCbor(bytes(deep('81', 1024)))).toBeTruthy();
      expect(errorOf(deep('81', 1025))).toEqual({ kind: 'depth', offset: 1024 });
      expect(errorOf(deep('a161', 3).replaceAll('a161', 'a16161'), { maxDepth: 2 })).toEqual({
        kind: 'depth',
        offset: 6,
      });
      expect(errorOf(deep('c6', 5), { maxDepth: 4 })).toEqual({ kind: 'depth', offset: 4 });
      // far past the stack, an error and not a RangeError
      expect(errorOf(deep('9f', 200_000), { maxDepth: 1e9 }).kind).toBe('depth');
    });

    it('drops nested self-describe tags without a depth level: a column at the bound under seven reads', () => {
      // 1023 arrays, seven self-describe tags, a float64 column's tag: the column at depth 1024, the bound
      const column = 'd856' + '48' + '000000000000f03f';
      const at = (arrays: number) => '81'.repeat(arrays) + 'd9d9f7'.repeat(7) + column;
      let value = decodeCbor(bytes(at(1023)), { tags: cborColumnDecoder });
      for (let i = 0; i < 1023; i++) value = (value as unknown[])[0];
      expect(Array.from(value as Float64Array)).toEqual([1]);
      // one array more: refused as before, at the column's tag (its offset past the arrays and the seven tags)
      expect(errorOf(at(1024), { tags: cborColumnDecoder })).toEqual({ kind: 'depth', offset: 1024 + 21 });
      // a run of them far past the stack reads: dropped in a loop, never recursed into
      expect(decodeCbor(bytes('d9d9f7'.repeat(200_000) + '01'))).toBe(1);
    });

    it('does not size arrays by their header (nested headers each claiming every byte left)', () => {
      const b = new Uint8Array(5 * 2000 + 1_000_000);
      for (let k = 0; k < 2000; k++) {
        b[5 * k] = 0x9a;
        new DataView(b.buffer).setUint32(5 * k + 1, 1_000_000);
      }
      expect(() => decodeCbor(b)).toThrow(CborError);
    });
  });

  it('fails only with a CborError over a seeded fuzz of mutated and random bytes', () => {
    let seed = 20261208;
    const rand = () => {
      seed = (seed * 1103515245 + 12345) & 0x7fffffff;
      return seed / 0x7fffffff;
    };
    const seeds = [
      encodeCbor({ a: [1, -300, 2 ** 40, 1.5, Number.NaN], s: 'héllo', b: Uint8Array.of(1, 2, 3), n: -(2n ** 70n) }),
      encodeCbor([new CborTag(1000, [1, { x: 'y' }]), new CborSimple(200), null, undefined, true], {
        selfDescribe: true,
      }),
      bytes('9f018202039f0405ffffbf6346756ef563416d7421ff7f657374726561646d696e67ff5f42010243030405ff'),
      encodeCbor([Float64Array.of(1, 2), Int16Array.of(-1), Uint8Array.of(3)], { tags: cborColumnEncoder }),
    ];
    // keeps a third of the tags, leaves a third as CborTag, refuses a third
    const hook: CborTagDecoder = (t, c) => {
      if (t % 3 === 2) throw new Error('refused');
      return t % 3 === 0 ? c : undefined;
    };
    let decoded = 0;
    for (let i = 0; i < 20_000; i++) {
      let input: Uint8Array;
      if (i % 4 === 3) {
        input = Uint8Array.from({ length: Math.floor(rand() * 32) }, () => Math.floor(rand() * 256));
      } else {
        input = seeds[Math.floor(rand() * seeds.length)].slice();
        const edits = 1 + Math.floor(rand() * 4);
        for (let e = 0; e < edits; e++) input[Math.floor(rand() * input.length)] = Math.floor(rand() * 256);
        if (rand() < 0.2) input = input.subarray(0, Math.floor(rand() * input.length));
      }
      try {
        decodeCbor(input, { tags: [undefined, hook, cborColumnDecoder][i % 3], maxDepth: 64 });
        decoded++;
      } catch (e) {
        if (!(e instanceof CborError)) throw new Error(`input ${Buffer.from(input).toString('hex')}: ${e}`);
        expect(e.offset).toBeGreaterThanOrEqual(0);
        expect(e.offset).toBeLessThanOrEqual(input.length);
      }
    }
    expect(decoded).toBeGreaterThan(100);
  });
});
