/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { illuminationReach } from '../../effects/reach.js';
import { DenoiseSteps, getDenoiseTolerance } from '../denoise.js';

describe("illumination's denoise", () => {
  it('takes less of the light for noise with every ray, within its interval', () => {
    expect(getDenoiseTolerance([0, 2], 1, 1)).toBe(2);
    expect(getDenoiseTolerance([0, 2], 1024, 1)).toBeCloseTo(2 / 512, 10);
    // the average of four images has half the noise of one
    expect(getDenoiseTolerance([0, 2], 8, 4)).toBeCloseTo(getDenoiseTolerance([0, 2], 16, 1), 10);
    expect(getDenoiseTolerance([0.1, 2], 256, 1)).toBe(0.1);
  });

  it('reads as far as its reach says', () => {
    const { denoise } = illuminationReach({ rayDistance: 1, bounces: 1, denoise: true }, 1);
    expect(denoise).toBe(DenoiseSteps.reduce((a, b) => a + b));
  });
});
