/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { VignetteEffect, VignetteParams } from '../index.js';

describe('the vignette', () => {
  it('draws where on with a strength', () => {
    const scene = undefined as never;
    const on = { name: 'on' as const, params: PD.getDefaultValues(VignetteParams) };
    expect(VignetteEffect.isEnabled(on, scene)).toBe(true);
    expect(VignetteEffect.isEnabled({ ...on, params: { ...on.params, strength: 0 } }, scene)).toBe(false);
    expect(VignetteEffect.isEnabled({ name: 'off', params: {} }, scene)).toBe(false);
  });

  it('is in the look group after chromatic aberration and grain, once on an accumulated image; its sliders live', () => {
    expect(VignetteEffect.stage).toBe('look');
    expect(VignetteEffect.classes).toEqual(['vignette']);
    expect(VignetteEffect.after).toEqual(['fringe', 'grain']);
    expect(VignetteEffect.phase).toBe('output');
    for (const k of ['strength', 'radius', 'softness'] as const) {
      expect((VignetteParams[k] as PD.Numeric).immediateUpdate, k).toBe(true);
    }
  });
});
