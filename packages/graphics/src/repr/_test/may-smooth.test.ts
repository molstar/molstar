/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { getColorSmoothingProps } from '@molstar/graphics/geo/geometry/base';
import { maySmooth } from '@molstar/graphics/repr/signatures';

const Auto = { name: 'auto', params: {} } as const;
const On = { name: 'on', params: { resolutionFactor: 2, sampleStride: 3 } } as const;
const Prefers = { color: { preferSmoothing: true } };
const Plain = { color: { preferSmoothing: false } };

describe('maySmooth', () => {
  it('follows the smoothing prop and the theme', () => {
    expect(maySmooth({ smoothColors: Auto, resolution: 1 }, Prefers)).toBe(true);
    expect(maySmooth({ smoothColors: Auto, resolution: 1 }, Plain)).toBe(false);
    expect(maySmooth({ smoothColors: On, resolution: 1 }, Plain)).toBe(true);
    expect(maySmooth({ smoothColors: { name: 'off', params: {} }, resolution: 1 }, Prefers)).toBe(false);
    expect(maySmooth({ resolution: 1 }, Prefers)).toBe(false);
  });

  it('says no where no surface smooths: a resolution of 3 or coarser, as the smoothing itself', () => {
    for (const resolution of [1, 2.9, 3, 8]) {
      const smooths = !!getColorSmoothingProps(Auto as any, true, resolution);
      expect(maySmooth({ smoothColors: Auto, resolution }, Prefers)).toBe(smooths);
      expect(maySmooth({ smoothColors: On, resolution }, Prefers)).toBe(resolution < 3);
    }
    // no resolution prop: by the prop and the theme alone (the grid's resolution decides later)
    expect(maySmooth({ smoothColors: Auto }, Prefers)).toBe(true);
  });
});
