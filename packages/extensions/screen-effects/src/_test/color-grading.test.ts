/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ColorGradingEffect, ColorGradingParams } from '../index.js';

const on = (params: Partial<PD.Values<typeof ColorGradingParams>>) => ({
  name: 'on' as const,
  params: { ...PD.getDefaultValues(ColorGradingParams), ...params },
});

describe('colour grading', () => {
  it('draws only where it changes something: off, or every value at its default, not drawn', () => {
    const scene = undefined as never;
    expect(ColorGradingEffect.isEnabled({ name: 'off', params: {} }, scene)).toBe(false);
    expect(ColorGradingEffect.isEnabled(on({}), scene)).toBe(false);
    for (const p of [{ exposure: 0.5 }, { contrast: 1.2 }, { saturation: 0 }, { gamma: 2 }]) {
      expect(ColorGradingEffect.isEnabled(on(p), scene), JSON.stringify(p)).toBe(true);
    }
  });

  it('is in the colour group, after a tone mapping, once on an accumulated image', () => {
    expect(ColorGradingEffect.stage).toBe('color');
    expect(ColorGradingEffect.classes).toEqual(['grade']);
    expect(ColorGradingEffect.after).toEqual(['tone']);
    expect(ColorGradingEffect.phase).toBe('output');
  });
});
