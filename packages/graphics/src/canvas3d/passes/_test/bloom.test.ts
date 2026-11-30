/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import type { GraphicsContext } from '../../../gl/context.js';
import { getBloomGain, getBloomLevelCount, getBloomReach, getBloomTargetType } from '../bloom.js';

describe('bloom', () => {
  it('takes as many levels as halve the height to about 4 texels, at most 7', () => {
    expect(getBloomLevelCount(1080)).toBe(7);
    expect(getBloomLevelCount(4320)).toBe(7);
    expect(getBloomLevelCount(256)).toBe(6);
    expect(getBloomLevelCount(64)).toBe(4);
    expect(getBloomLevelCount(8)).toBe(1);
    expect(getBloomLevelCount(1)).toBe(1);
  });

  it('maps the reach, in heights of the image, to the levels drawn and the tap spread, continuous between counts', () => {
    // level k spans about 2^k pixels: a sixteenth of 512 pixels is 32, five levels
    expect(getBloomReach(1 / 16, 7, 512)).toEqual({ levels: 5, spread: 0.75, x: 5 });
    // the same reach the same part of the image at any size (the levels by the size)
    expect(getBloomReach(1 / 16, 7, 1024).x).toBe(6);
    expect(getBloomReach(1 / 16, 5, 256).x).toBe(4);
    // a single level at least, the chain's depth at most
    expect(getBloomReach(0, 7, 512)).toEqual({ levels: 1, spread: 0.75, x: 1 });
    expect(getBloomReach(0.25, 7, 4096)).toEqual({ levels: 7, spread: 0.75, x: 7 });
    // just below a level count: the previous count at the widest spread
    const below = getBloomReach(1 / 16 - 0.0001, 7, 512);
    expect(below.levels).toBe(4);
    expect(below.spread).toBeGreaterThan(1.49);
    // more levels the larger the reach
    let last = 0;
    for (let r = 0; r <= 0.25; r += 0.01) {
      const { x } = getBloomReach(r, 7, 1080);
      expect(x).toBeGreaterThanOrEqual(last);
      last = x;
    }
    // the default about five levels at 1080p, as before the reach was in heights of the image
    expect(getBloomReach(0.035, 7, 1080).levels).toBe(5);
  });

  it('scales the levels by the reach, not their count: no step in brightness where a level is added', () => {
    // each level about as much light as the next: the sum is the average by the levels drawn, continuous in `x`
    const below = getBloomReach(1 / 16 - 1e-6, 7, 512);
    const at = getBloomReach(1 / 16, 7, 512);
    expect(below.levels).toBe(at.levels - 1);
    expect(getBloomGain(1, below.x)).toBeCloseTo(getBloomGain(1, at.x), 4);
    expect(getBloomGain(2, at.x)).toBeCloseTo(2 * getBloomGain(1, at.x));
  });

  it('draws into half-float targets where the context renders into and filters them, else 8-bit', () => {
    const graphics = (halfFloatRenderTarget: boolean, halfFloatTextureLinear: boolean) =>
      ({ capabilities: { halfFloatRenderTarget, halfFloatTextureLinear } }) as unknown as GraphicsContext;
    expect(getBloomTargetType(graphics(true, true))).toBe('fp16');
    expect(getBloomTargetType(graphics(true, false))).toBe('uint8');
    expect(getBloomTargetType(graphics(false, true))).toBe('uint8');
  });
});
