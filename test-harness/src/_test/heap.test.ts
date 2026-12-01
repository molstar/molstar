/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { controlCaught, LIMIT, leaking, SCALED_LIMIT } from '../heap.js';

// How a guard reads its control (heap.ts), on readings given by hand: no collector needed.

describe('heap: the control', () => {
  it('is seen as growth at the limit or past it, as a scaling that is not flat, or as a refused run', () => {
    expect(controlCaught(() => LIMIT)).toBe(true);
    expect(controlCaught(() => LIMIT + 1)).toBe(true);
    expect(controlCaught(() => LIMIT - 1)).toBe(false);
    expect(controlCaught(() => 10, 10)).toBe(true);
    expect(controlCaught(() => ({ short: 10, long: 20, scaled: 10 }))).toBe(false);
    expect(controlCaught(() => ({ short: 0, long: SCALED_LIMIT, scaled: SCALED_LIMIT }))).toBe(true);
    expect(controlCaught(() => ({ short: LIMIT, long: LIMIT, scaled: 0 }))).toBe(true);
    const refused = () => {
      throw new Error('3 GC(s) ran during the measured run, twice: it hides allocation. Make the run shorter.');
    };
    expect(controlCaught(refused)).toBe(true);
  });

  it('passes on any other failure of the guard', () => {
    const broken = () => {
      throw new Error('the fixture did not load');
    };
    expect(() => controlCaught(broken)).toThrow('the fixture did not load');
  });

  it('runs the step, then leaks', () => {
    const order: string[] = [];
    const control = leaking((i) => order.push(`step ${i}`));
    control(7);
    control(8);
    expect(order).toEqual(['step 7', 'step 8']);
  });
});
