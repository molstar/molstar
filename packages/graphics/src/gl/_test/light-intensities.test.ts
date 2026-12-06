/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Color } from '@molstar/core/util/color';
import { getDisplayLight, getLightIntensities, RendererParams } from '../renderer.js';

const light = (...intensities: number[]) =>
  intensities.map((intensity) => ({ ...RendererParams.light.defaultValue[0], intensity }));
/** what the light term `l` shows as once encoded (the sRGB encode about its 1/2.2 power) */
const shown = (l: number) => l ** (1 / 2.2);

describe('the light intensities by colour space', () => {
  it('are as set in display', () => {
    expect(getLightIntensities(0.4, light(0.6), 'display')).toEqual({ ambient: 0.4, keyScale: 1 });
  });

  it('keep the unlit and the fully lit side as in display in linear, the key lights scaled alike', () => {
    const { ambientIntensity } = PD.getDefaultValues(RendererParams);
    const lights = light(0.6);
    const { ambient, keyScale } = getLightIntensities(ambientIntensity, lights, 'linear');
    expect(ambient).toBeCloseTo(0.4 ** 2.2, 6);
    expect(shown(ambient)).toBeCloseTo(0.4, 6);
    expect(shown(ambient + 0.6 * keyScale)).toBeCloseTo(1, 6);
    // halfway between: near display's 0.7 (0.77: the ends kept, the middle a little lighter)
    expect(shown(ambient + 0.3 * keyScale)).toBeCloseTo(0.77, 2);
    // two lights: their sum kept in proportion
    const two = getLightIntensities(0.2, light(0.5, 0.3), 'linear');
    expect(shown(two.ambient + (0.5 + 0.3) * two.keyScale)).toBeCloseTo(1, 6);
    // no key light: nothing to scale
    expect(getLightIntensities(0.5, [], 'linear').keyScale).toBe(1);
  });
});

describe('the lights for effects', () => {
  it('are in display values whatever the colour space: colours as set, intensities applied', () => {
    const lights = [{ ...RendererParams.light.defaultValue[0], color: Color(0xff8000), intensity: 0.5 }];
    const l = getDisplayLight(lights, Color(0x808080), 0.4);
    expect(l.count).toBe(1);
    expect(l.color[0]).toBeCloseTo(0.5, 6);
    expect(l.color[1]).toBeCloseTo((0x80 / 255) * 0.5, 6);
    expect(l.color[2]).toBe(0);
    expect(l.ambient[0]).toBeCloseTo((0x80 / 255) * 0.4, 6);
    // the direction as the renderer's: inclination 150, azimuth 320 by default
    expect(l.direction[2]).toBeCloseTo(Math.cos((150 * Math.PI) / 180), 6);
  });
});
