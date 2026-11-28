/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { DepthTintEffect, DepthTintParams } from '../index.js';

describe('the depth tint', () => {
  it('draws where on with a strength or a desaturation, and a start before the far plane', () => {
    const scene = undefined as never;
    const on = { name: 'on' as const, params: PD.getDefaultValues(DepthTintParams) };
    const at = (p: Partial<typeof on.params>) =>
      DepthTintEffect.isEnabled({ ...on, params: { ...on.params, ...p } }, scene);
    expect(DepthTintEffect.isEnabled(on, scene)).toBe(true);
    expect(at({ strength: 0 })).toBe(true);
    expect(at({ strength: 0, desaturation: 0 })).toBe(false);
    expect(at({ start: 1 })).toBe(false);
    expect(DepthTintEffect.isEnabled({ name: 'off', params: {} }, scene)).toBe(false);
  });

  it('is in the color group after tone mapping, before grading, reading the depth; its sliders live', () => {
    expect(DepthTintEffect.stage).toBe('color');
    expect(DepthTintEffect.classes).toEqual(['tint']);
    expect(DepthTintEffect.after).toEqual(['tone']);
    expect(DepthTintEffect.before).toEqual(['grade']);
    expect(DepthTintEffect.reads).toEqual(['depth']);
    expect(DepthTintEffect.phase).toBe('output');
    for (const k of ['strength', 'desaturation', 'start', 'end'] as const) {
      expect((DepthTintParams[k] as PD.Numeric).immediateUpdate, k).toBe(true);
    }
  });
});
