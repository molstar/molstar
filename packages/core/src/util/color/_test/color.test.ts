/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Vec3 } from '../../../math/linear-algebra.js';
import { Color } from '../color.js';

describe('Color.toVec3Linear', () => {
  it('decodes sRGB to linear light: black and white kept, mid-grey about 0.214, unquantized', () => {
    expect(Array.from(Color.toVec3Linear(Vec3(), Color(0x000000)))).toEqual([0, 0, 0]);
    expect(Array.from(Color.toVec3Linear(Vec3(), Color(0xffffff)))).toEqual([1, 1, 1]);
    const grey = Color.toVec3Linear(Vec3(), Color(0x808080));
    expect(grey[0]).toBeCloseTo(0.2158605, 6);
    // a dark channel keeps its precision (8-bit linear would round it to 0 or 1/255)
    const dark = Color.toVec3Linear(Vec3(), Color(0x010203));
    expect(dark[0]).toBeCloseTo(1 / 255 / 12.92, 8);
    expect(dark[2]).toBeCloseTo(3 / 255 / 12.92, 8);
  });

  it('is the inverse of the linear-to-sRGB encode, channel by channel', () => {
    const c = Color.toVec3Linear(Vec3(), Color(0x3366cc));
    const encode = (x: number) => (x < 0.0031308 ? x * 12.92 : 1.055 * x ** (1 / 2.4) - 0.055);
    expect(Math.round(encode(c[0]) * 255)).toBe(0x33);
    expect(Math.round(encode(c[1]) * 255)).toBe(0x66);
    expect(Math.round(encode(c[2]) * 255)).toBe(0xcc);
  });
});
