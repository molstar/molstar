/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { getToneMappingGreyExposure, reinhard } from '../tone-curves.js';

const close = (a: number[], b: number[], digits = 12) => a.forEach((v, i) => expect(v).toBeCloseTo(b[i], digits));

describe('the tone curves on the CPU', () => {
  it('keep middle grey at white 1 at the exposures calibrated over the programs', () => {
    expect(getToneMappingGreyExposure('agx')).toBeCloseTo(-2.2615, 2);
    expect(getToneMappingGreyExposure('aces')).toBeCloseTo(-0.6556, 2);
    expect(getToneMappingGreyExposure('neutral')).toBeCloseTo(0.1625, 2);
    // extended Reinhard at white 1: the identity, no exposure
    expect(getToneMappingGreyExposure('reinhard')).toBeCloseTo(0, 6);
  });

  it('extended Reinhard: the identity at white 1, its white to 1 above, the hue kept', () => {
    for (const c of [
      [0.5, 0.1, 0.02],
      [1, 1, 1],
      [0.03, 0.08, 0.79],
    ] as [number, number, number][]) {
      close(reinhard(c, 1), c);
    }
    close(reinhard([4, 4, 4], 4), [1, 1, 1]);
    // an emitter's hue: its channels' ratios kept (by its luminance), its luminance below 1
    const [r, g, b] = reinhard([2, 1.2, 0.2], 4);
    expect(g / r).toBeCloseTo(0.6, 12);
    expect(b / r).toBeCloseTo(0.1, 12);
    expect(0.2126 * r + 0.7152 * g + 0.0722 * b).toBeLessThan(1);
    // increasing with the light
    let last = 0;
    for (let l = 0.1; l < 4; l += 0.1) {
      const v = reinhard([l, l, l], 4)[0];
      expect(v).toBeGreaterThan(last);
      last = v;
    }
  });

  it('take more exposure at a higher white: the mid-tones kept, not darkened', () => {
    for (const operator of ['agx', 'aces', 'neutral', 'reinhard'] as const) {
      const at = [1, 2, 4, 8, 16].map((white) => getToneMappingGreyExposure(operator, white));
      for (let i = 1; i < at.length; ++i) expect(at[i], `${operator} ${i}`).toBeGreaterThan(at[i - 1]);
    }
  });
});
