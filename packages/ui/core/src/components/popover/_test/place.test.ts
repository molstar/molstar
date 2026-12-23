/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { type FloatAsk, type FloatBox, placeFloat } from '../place.js';

// Where a floating part goes by its anchor (popover §2), in a window of 400 by 300.

const bounds: FloatBox = { left: 0, top: 0, right: 400, bottom: 300 };
const box = (left: number, top: number, width = 0, height = 0): FloatBox => ({
  left,
  top,
  right: left + width,
  bottom: top + height,
});
const put = (anchor: FloatBox, ask: Partial<FloatAsk> = {}) => {
  const { x, y, side } = placeFloat({
    anchor,
    bounds,
    width: 100,
    height: 80,
    side: 'below',
    align: 'start',
    gap: 4,
    shift: 0,
    ...ask,
  });
  return [side, x, y];
};

describe('a floating part’s place', () => {
  it('on the side asked, a gap from its anchor, by its first edge, its middle or its last', () => {
    const a = box(150, 100, 40, 20);
    expect(put(a)).toEqual(['below', 150, 124]);
    expect(put(a, { align: 'center' })).toEqual(['below', 120, 124]);
    expect(put(a, { align: 'end' })).toEqual(['below', 90, 124]);
    expect(put(a, { side: 'above' })).toEqual(['above', 150, 16]);
    expect(put(a, { side: 'right' })).toEqual(['right', 194, 100]);
    expect(put(a, { side: 'left', align: 'end' })).toEqual(['left', 46, 40]);
    // a menu's padding past the button's edge, its icons under the button's
    expect(put(a, { shift: 4 })).toEqual(['below', 146, 124]);
    expect(put(a, { side: 'right', shift: 6 })).toEqual(['right', 194, 94]);
  });

  it('on the other side where it does not fit; where neither holds it, on the roomier, inside the window', () => {
    expect(put(box(150, 230, 40, 20))).toEqual(['above', 150, 146]);
    expect(put(box(320, 100, 40, 20), { side: 'right' })).toEqual(['left', 216, 100]);
    expect(put(box(150, 180, 40, 20), { height: 200 })).toEqual(['above', 150, 4]);
    expect(put(box(150, 80, 40, 20), { side: 'above', height: 280 })).toEqual(['below', 150, 16]);
  });

  it('each corner of the window: by the other edge where that is inside, never past the room at the edges', () => {
    expect(put(box(0, 0, 20, 20))).toEqual(['below', 4, 24]);
    expect(put(box(376, 0, 20, 20))).toEqual(['below', 296, 24]);
    expect(put(box(376, 276, 20, 20))).toEqual(['above', 296, 192]);
    expect(put(box(4, 276, 20, 20), { align: 'end' })).toEqual(['above', 4, 192]);
    expect(put(box(376, 270, 20, 20), { side: 'left' })).toEqual(['left', 272, 210]);
    // wider than the window: from its first edge
    expect(put(box(10, 10, 20, 20), { width: 500 })).toEqual(['below', 4, 34]);
  });

  it('by a point: below and after it, before it near the last edge, above it near the bottom', () => {
    expect(put(box(200, 100), { gap: 0 })).toEqual(['below', 200, 100]);
    expect(put(box(390, 290), { gap: 0 })).toEqual(['above', 290, 210]);
  });

  it('a side given is kept; the room there is said', () => {
    const ask = { anchor: box(150, 230, 40, 20), bounds, width: 100, height: 80, gap: 4, shift: 0 } as const;
    const kept = placeFloat({ ...ask, side: 'below', align: 'start' }, 'below');
    expect([kept.side, kept.room, kept.y]).toEqual(['below', 42, 216]);
  });
});
