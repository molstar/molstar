/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { LodView } from '../renderable.js';
import { createViewNumbers } from '../renderer/view-numbers.js';

const view = (x: number) => Float64Array.of(1, x, 3);
/** the numbers of views set a frame each */
const createByFrame = () => {
  const numberOf = createViewNumbers();
  let frame = 0;
  return (values: Float64Array) => numberOf(values, ++frame);
};

describe('the number of a culling view', () => {
  it('is the same for the same values, of cameras taking turns too', () => {
    const numberOf = createByFrame();
    const values = view(1);
    const a = numberOf(values);
    // kept by value: the renderer's array is the next view's
    values[1] = 2;
    const b = numberOf(values);
    expect(a).toBeGreaterThan(0);
    expect(b).not.toBe(a);
    for (let i = 0; i < 20; ++i) {
      expect(numberOf(view(1))).toBe(a);
      expect(numberOf(view(2))).toBe(b);
    }
  });

  it('stays for a view set every frame while another moves', () => {
    const numberOf = createByFrame();
    const still = numberOf(view(0));
    const seen = new Set([still]);
    for (let i = 1; i < 100; ++i) {
      seen.add(numberOf(view(i)));
      expect(numberOf(view(0))).toBe(still);
    }
    expect(seen.size).toBe(100);
    // one not set for long has another, never one had by another view
    expect(seen.has(numberOf(view(1)))).toBe(false);
  });

  it('stays for each view of a frame, however many it draws (screen objects have a camera each)', () => {
    const numberOf = createViewNumbers();
    const numbers = (frame: number) => Array.from({ length: 50 }, (_, i) => numberOf(view(i), frame));
    const first = numbers(1);
    expect(new Set(first).size).toBe(50);
    // set again in the frame, by the passes after, and in the next
    expect(numbers(1)).toEqual(first);
    expect(numbers(2)).toEqual(first);
    // let go once others are drawn
    for (let frame = 3; frame < 80; ++frame) numberOf(view(1000 + frame), frame);
    expect(numbers(80).some((n) => first.includes(n))).toBe(false);
  });

  it("is never another renderer's, nor a ghost's", () => {
    const [one, other] = [createByFrame(), createByFrame()];
    const numbers = [one(view(1)), other(view(1)), one(view(2)), other(view(2))];
    const all = numbers.flatMap((n) => [n, LodView.getGhostVersion(n)]);
    expect(new Set(all).size).toBe(8);
    expect(LodView.getGhostVersion(0)).toBe(0);
  });
});
