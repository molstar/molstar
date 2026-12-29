/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Paul Pillot <paul.pillot@tandemai.com>
 */

import { describe, expect, it } from 'vitest';
import { ElementSymbol } from '../../../types.js';
import { isHydrogenElement } from '../types.js';

describe('isHydrogenElement', () => {
  it('is true for every hydrogen isotope: H, D, T', () => {
    for (const s of ['H', 'D', 'T', 'h', 'd']) expect(isHydrogenElement(ElementSymbol(s))).toBe(true);
  });

  it('is false for other elements, and for those whose symbol starts with H, D or T', () => {
    for (const s of ['HE', 'HG', 'HF', 'DY', 'TI', 'C', 'N', 'X', '']) {
      expect(isHydrogenElement(ElementSymbol(s))).toBe(false);
    }
  });
});
