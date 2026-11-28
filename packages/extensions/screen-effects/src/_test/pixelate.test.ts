/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { PixelateEffect, PixelateParams } from '../index.js';

describe('pixelate', () => {
  it('draws when on: blocks of 8 pixels, all colours by default', () => {
    const scene = undefined as never;
    expect(PixelateEffect.isEnabled({ name: 'off', params: {} }, scene)).toBe(false);
    const params = PD.getDefaultValues(PixelateParams);
    expect(params).toEqual({ size: 8, levels: 0 });
    expect(PixelateEffect.isEnabled({ name: 'on', params }, scene)).toBe(true);
  });

  it('is in the final group after sharpening, before grain and the colour vision simulation', () => {
    expect(PixelateEffect.stage).toBe('final');
    expect(PixelateEffect.after).toEqual(['sharpen']);
    expect(PixelateEffect.before).toEqual(['grain', 'simulate']);
    expect(PixelateEffect.phase).toBe('output');
  });
});
