/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { DitherEffect, DitherParams, getGrainPixels } from '../index.js';

describe('dither', () => {
  it('draws when on: deband by default, no grain', () => {
    const scene = undefined as never;
    expect(DitherEffect.isEnabled({ name: 'off', params: {} }, scene)).toBe(false);
    const params = PD.getDefaultValues(DitherParams);
    expect(params).toEqual({ deband: true, grain: 0, grainSize: 0.001 });
    expect(DitherEffect.isEnabled({ name: 'on', params }, scene)).toBe(true);
  });

  it('sizes its grain by the image: about a pixel at 1080p by default, a pixel at least', () => {
    expect(getGrainPixels(0.001, 1080)).toBeCloseTo(1.08);
    expect(getGrainPixels(0.001, 4320)).toBeCloseTo(4.32);
    expect(getGrainPixels(0.001, 256)).toBe(1);
  });

  it('is in the final group after sharpening, before the colour vision simulation, once on an accumulated image', () => {
    expect(DitherEffect.stage).toBe('final');
    expect(DitherEffect.after).toEqual(['sharpen']);
    expect(DitherEffect.before).toEqual(['simulate']);
    expect(DitherEffect.phase).toBe('output');
  });
});
