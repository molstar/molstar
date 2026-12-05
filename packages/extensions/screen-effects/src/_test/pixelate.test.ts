/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { getPixelateBlockPixels, PixelateEffect, PixelateParams } from '../index.js';

describe('pixelate', () => {
  it('draws when on: blocks of 8 pixels at 1080p, all colours by default', () => {
    const scene = undefined as never;
    expect(PixelateEffect.isEnabled({ name: 'off', params: {} }, scene)).toBe(false);
    const params = PD.getDefaultValues(PixelateParams);
    expect(params).toEqual({ blockSize: 0.0075, levels: 0 });
    expect(PixelateEffect.isEnabled({ name: 'on', params }, scene)).toBe(true);
    expect(getPixelateBlockPixels(params.blockSize, 1080)).toBe(8);
  });

  it('sizes its blocks by the image: the same part of it at any size, whole pixels, 2 at least', () => {
    expect(getPixelateBlockPixels(1 / 32, 256)).toBe(8);
    expect(getPixelateBlockPixels(1 / 32, 2048)).toBe(64);
    expect(getPixelateBlockPixels(0.01, 1080)).toBe(11);
    expect(getPixelateBlockPixels(0.002, 256)).toBe(2);
    // values set without it: the default's
    expect(getPixelateBlockPixels(undefined, 1080)).toBe(8);
  });

  it('drops a saved `size` (pixels), the block size its default', () => {
    const params = PD.normalizeParams(PixelateParams, { size: 32, levels: 4 } as never, 'all');
    expect(params).toEqual({ blockSize: 0.0075, levels: 4 });
  });

  it('is in the final group after sharpening, before grain and the colour vision simulation', () => {
    expect(PixelateEffect.stage).toBe('final');
    expect(PixelateEffect.after).toEqual(['sharpen']);
    expect(PixelateEffect.before).toEqual(['grain', 'simulate']);
    expect(PixelateEffect.phase).toBe('output');
  });
});
