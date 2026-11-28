/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import type { GraphicsContext } from '../../../gl/context.js';
import { getBloomLevelCount, getBloomReach, getBloomTargetType } from '../bloom.js';

describe('bloom', () => {
  it('takes as many levels as halve the height to about 4 texels, at most 7', () => {
    expect(getBloomLevelCount(1080)).toBe(7);
    expect(getBloomLevelCount(4320)).toBe(7);
    expect(getBloomLevelCount(256)).toBe(6);
    expect(getBloomLevelCount(64)).toBe(4);
    expect(getBloomLevelCount(8)).toBe(1);
    expect(getBloomLevelCount(1)).toBe(1);
  });

  it('maps the radius to the levels drawn and the tap spread, the reach continuous between level counts', () => {
    expect(getBloomReach(0, 7)).toEqual({ levels: 1, spread: 0.75, x: 1 });
    expect(getBloomReach(1, 7)).toEqual({ levels: 7, spread: 0.75, x: 7 });
    const half = getBloomReach(0.25, 7);
    expect(half.levels).toBe(4);
    expect(half.spread).toBeCloseTo(0.75);
    // just below a level count: the previous count at the widest spread
    const below = getBloomReach(0.249, 7);
    expect(below.levels).toBe(3);
    expect(below.spread).toBeGreaterThan(1.49);
    // more reach the larger the radius
    let last = 0;
    for (let r = 0; r <= 1; r += 0.05) {
      const { x } = getBloomReach(r, 7);
      expect(x).toBeGreaterThanOrEqual(last);
      last = x;
    }
    // a single level whatever the radius
    expect(getBloomReach(1, 1)).toEqual({ levels: 1, spread: 0.75, x: 1 });
  });

  it('draws into half-float targets where the context renders into and filters them, else 8-bit', () => {
    const graphics = (halfFloatRenderTarget: boolean, halfFloatTextureLinear: boolean) =>
      ({ capabilities: { halfFloatRenderTarget, halfFloatTextureLinear } }) as unknown as GraphicsContext;
    expect(getBloomTargetType(graphics(true, true))).toBe('fp16');
    expect(getBloomTargetType(graphics(true, false))).toBe('uint8');
    expect(getBloomTargetType(graphics(false, true))).toBe('uint8');
  });
});
