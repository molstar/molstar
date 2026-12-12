/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import vm from 'node:vm';
import { describe, expect, it } from 'vitest';
import { ReadonlyUint8Array } from '../type-helpers.js';

describe('ReadonlyUint8Array.is', () => {
  it('is true for bytes of this realm, a view on part of a buffer included', () => {
    expect(ReadonlyUint8Array.is(new Uint8Array(4))).toBe(true);
    expect(ReadonlyUint8Array.is(new Uint8Array(new ArrayBuffer(8), 2, 3))).toBe(true);
    expect(ReadonlyUint8Array.is(new Uint8Array(4).subarray(1))).toBe(true);
  });

  it('is true for bytes of another realm (a vm context)', () => {
    const foreign = vm.runInNewContext('new Uint8Array([1, 2, 3])');
    expect(foreign instanceof Uint8Array).toBe(false);
    expect(ReadonlyUint8Array.is(foreign)).toBe(true);
  });

  it('is false for other typed arrays, a DataView, a buffer, a string, an array and nothing', () => {
    for (const x of [
      new Int8Array(4),
      new Uint8ClampedArray(4),
      new Uint16Array(4),
      new Float32Array(4),
      new DataView(new ArrayBuffer(4)),
      new ArrayBuffer(4),
      'bytes',
      [1, 2, 3],
      { length: 3, 0: 1 },
      null,
      undefined,
    ]) {
      expect(ReadonlyUint8Array.is(x), String(x)).toBe(false);
    }
    expect(ReadonlyUint8Array.is(vm.runInNewContext('new Int8Array(2)'))).toBe(false);
  });
});
