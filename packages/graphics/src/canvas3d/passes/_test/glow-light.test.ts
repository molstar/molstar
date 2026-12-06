/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Scene } from '@molstar/graphics/gl/scene';
import { isGlowLightTransparent } from '../../effects/params.js';
import { getGlowLightCellLevel, GlowLightParams } from '../glow-light.js';

describe('glow light', () => {
  it('takes cells at least as large as the radius on screen, 8 to 2048 pixels', () => {
    expect(getGlowLightCellLevel(0)).toBe(0);
    expect(getGlowLightCellLevel(Number.NaN)).toBe(0);
    expect(getGlowLightCellLevel(8)).toBe(0);
    expect(getGlowLightCellLevel(9)).toBe(1);
    expect(getGlowLightCellLevel(16)).toBe(1);
    expect(getGlowLightCellLevel(100)).toBe(4);
    expect(getGlowLightCellLevel(1e6)).toBe(8);
    // the cells cover the radius: three of them reach the three radii the light ends at
    for (const r of [10, 30, 90, 270]) expect(8 * 2 ** getGlowLightCellLevel(r)).toBeGreaterThanOrEqual(r);
  });

  it('lights the transparent layer only with transparency on, in a transparent scene, its transparency blended', () => {
    const params = PD.getDefaultValues(GlowLightParams);
    expect(params.transparency).toBe(true);
    const on = { name: 'on' as const, params };
    const transparent = { opacityAverage: 0.5 } as Scene;
    const opaque = { opacityAverage: 1 } as Scene;
    expect(isGlowLightTransparent(transparent, on, true)).toBe(true);
    expect(isGlowLightTransparent(opaque, on, true)).toBe(false);
    expect(isGlowLightTransparent(transparent, on, false)).toBe(false);
    expect(isGlowLightTransparent(transparent, { name: 'on', params: { ...params, transparency: false } }, true)).toBe(
      false,
    );
    expect(isGlowLightTransparent(transparent, { name: 'off', params: {} }, true)).toBe(false);
  });
});
