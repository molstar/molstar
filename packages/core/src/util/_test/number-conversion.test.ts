/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { fromHalfFloat, toHalfFloat, toHalfFloatArray } from '../number-conversion.js';

describe('toHalfFloatArray', () => {
  it('converts each value as `toHalfFloat` does', () => {
    const values: number[] = [0, -0, 1, -1, 0.5, 65504, 65503.9, -65504, 65505, 1e9, -1e9, Infinity, -Infinity];
    // every exponent, the smallest halves and those below them
    for (let e = -40; e <= 20; ++e) for (const m of [1, 1.25, 1.7, 1.9999]) values.push(m * 2 ** e, -m * 2 ** e);
    const array = Float32Array.from(values);
    expect([...toHalfFloatArray(array)]).toEqual([...array].map(toHalfFloat));
  });

  it('keeps a NaN', () => {
    expect(fromHalfFloat(toHalfFloatArray(Float32Array.of(NaN))[0])).toBeNaN();
  });

  it('reads a part of a buffer and writes into the array given', () => {
    const out = new Uint16Array(5).fill(7);
    const part = Float32Array.of(9, 0.25, 2, 9).subarray(1, 3);
    expect(toHalfFloatArray(part, out)).toBe(out);
    expect([...out]).toEqual([toHalfFloat(0.25), toHalfFloat(2), 7, 7, 7]);
  });
});
