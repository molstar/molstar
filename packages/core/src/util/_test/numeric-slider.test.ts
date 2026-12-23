/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { expect, it } from 'vitest';
import { numericSlider } from '../numeric-slider.js';

it('a linear slider moves by the value, a log one by its logarithm, rounded and clamped', () => {
  expect(numericSlider({ min: 0, max: 20, step: 0.1 })).toMatchObject({ log: false, min: 0, max: 20, step: 0.1 });
  const log = numericSlider({ min: 1, max: 2 ** 20, scale: 'log' });
  expect(log.value((log.min + log.max) / 2)).toBe(1020);
  expect(log.value(log.position(4.567))).toBe(4.57);
  expect(log.value(log.max + 1)).toBe(2 ** 20);
});

it('a log scale that does not start above 0 is linear', () => {
  expect(numericSlider({ min: 0, max: 10, scale: 'log' }).log).toBe(false);
});
