/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { DitherEffect, DitherParams } from '../index.js';

describe('dither', () => {
  it('draws when on: deband by default, no grain', () => {
    const scene = undefined as never;
    expect(DitherEffect.isEnabled({ name: 'off', params: {} }, scene)).toBe(false);
    const params = PD.getDefaultValues(DitherParams);
    expect(params).toEqual({ deband: true, grain: 0 });
    expect(DitherEffect.isEnabled({ name: 'on', params }, scene)).toBe(true);
  });

  it('is in the final group after sharpening, before the colour vision simulation, once on an accumulated image', () => {
    expect(DitherEffect.stage).toBe('final');
    expect(DitherEffect.after).toEqual(['sharpen']);
    expect(DitherEffect.before).toEqual(['simulate']);
    expect(DitherEffect.phase).toBe('output');
  });
});
