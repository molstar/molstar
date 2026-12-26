/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { describe, expect, it } from 'vitest';
import { scaleBar } from '../scale-bar-model.js';

describe('scaleBar', () => {
  const model = (per: number | undefined, options = {}) => {
    const perPixel = new State(per);
    const bar = scaleBar({ perPixel, ...options });
    return { perPixel, bar, says: () => [bar.value.value, bar.width.value] };
  };

  it('the largest round length that fits its width, and how long that is', () => {
    const { perPixel, says } = model(0.1);
    expect(says()).toEqual([10, 100]);
    perPixel.set(0.05);
    expect(says()).toEqual([5, 100]);
    perPixel.set(0.0999);
    expect(says()).toEqual([10, 100]);
    perPixel.set(1);
    expect(says()).toEqual([100, 100]);
    expect(model(1, { maxWidth: 240 }).says()).toEqual([200, 200]);
  });

  it('nothing to measure, nothing drawn', () => {
    for (const per of [undefined, 0, -1, Number.NaN, Number.POSITIVE_INFINITY])
      expect(model(per).says()).toEqual([undefined, 0]);
  });

  it('no longer than its room; with less than the least, not drawn', () => {
    const { bar, says } = model(1);
    bar.setRoom(90);
    expect(says()).toEqual([50, 50]);
    bar.setRoom(59.9);
    expect(says()).toEqual([undefined, 0]);
    bar.setRoom(400);
    expect(says()).toEqual([100, 100]);
    // a bar asked to be small is drawn at that
    expect(model(1, { maxWidth: 40 }).says()).toEqual([20, 20]);
  });
});
