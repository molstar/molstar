/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { getIterationSample } from '../jitter.js';

/** each iteration's sample */
const plan = (iterations: number, samples: number) =>
  Array.from({ length: iterations }, (_, i) => getIterationSample(i, iterations, samples));

describe("illumination's iterations over jitter samples", () => {
  it('trace each sample as many times in a row', () => {
    const p = plan(8, 2);
    expect(p.map((s) => s.index)).toEqual([0, 0, 0, 0, 1, 1, 1, 1]);
    expect(p.map((s) => s.first)).toEqual([true, false, false, false, true, false, false, false]);
    expect(p.map((s) => s.last)).toEqual([false, false, false, true, false, false, false, true]);
    expect(p.map((s) => s.before)).toEqual([0, 0, 0, 0, 1, 1, 1, 1]);
  });

  it('trace a sample each, spread over them, where they are fewer', () => {
    expect(plan(2, 32)).toEqual([
      { index: 0, first: true, last: true, before: 0 },
      { index: 16, first: true, last: true, before: 1 },
    ]);
  });

  it('weigh every sample traced the same', () => {
    for (let level = 0; level <= 5; ++level) {
      for (let k = 0; k <= 7; ++k) {
        // a running average: a sample complete takes `1 / (before + 1)` of it
        const weights: number[] = [];
        for (const { last, before } of plan(2 ** k, 2 ** level)) {
          if (!last) continue;
          const weight = 1 / (before + 1);
          weights.forEach((w, i) => (weights[i] = w * (1 - weight)));
          weights.push(weight);
        }
        const count = Math.min(2 ** k, 2 ** level);
        expect(weights.length).toBe(count);
        for (const w of weights) expect(w).toBeCloseTo(1 / count, 10);
      }
    }
  });
});
