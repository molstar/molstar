/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Where lenses go (_spec/composition.md "Hover card", A lens): never over what is pointed at nor a pin while there is room.

import { describe, expect, it } from 'vitest';
import { followPlace, numberPlaces, pinPlace } from '../lens-place.js';

const within = { left: 8, top: 8, right: 992, bottom: 692 };
const o = { x: 500, width: 400, height: 150, clear: { top: 300, bottom: 400 }, within, pins: [] };

describe('the lens at the pointer', () => {
  it('is centred on the cell below, above where there is no room, in the window at its edges', () => {
    expect(followPlace(o)).toEqual({ left: 300, top: 406, side: 'below' });
    expect(followPlace({ ...o, clear: { top: 500, bottom: 600 } })).toEqual({ left: 300, top: 344, side: 'above' });
    expect(followPlace({ ...o, x: 20 }).left).toBe(8);
    expect(followPlace({ ...o, x: 980 }).left).toBe(592);
  });

  it('is beside or past a pin, never over it', () => {
    const pin = { left: 300, top: 406, right: 700, bottom: 556 };
    const at = followPlace({ ...o, pins: [pin] });
    expect(at.side).toBe('above');
    const both = [pin, { left: 300, top: 144, right: 700, bottom: 294 }];
    const far = followPlace({ ...o, width: 280, pins: both });
    for (const p of both)
      expect(far.left + 280 <= p.left || far.left >= p.right || far.top + 150 <= p.top || far.top >= p.bottom).toBe(
        true,
      );
  });

  it('stays on its side while the other is little better', () => {
    const pins = [{ left: 480, top: 406, right: 520, bottom: 440 }];
    const now = followPlace({ ...o, pins });
    expect(followPlace({ ...o, pins, now, x: 505 }).side).toBe(now.side);
  });
});

it('keeps a pin in the window and off the section, while there is room past it', () => {
  const off = { left: 0, top: 300, right: 1000, bottom: 400 };
  expect(pinPlace(-50, 20, 400, 150, within)).toEqual({ left: 8, top: 20 });
  expect(pinPlace(100, 200, 400, 150, within, off)).toEqual({ left: 100, top: 144 });
  expect(pinPlace(100, 350, 400, 150, within, off)).toEqual({ left: 100, top: 406 });
  // a view as tall as the window: where it is
  expect(pinPlace(100, 200, 400, 150, within, { ...off, top: 0, bottom: 700 })).toEqual({ left: 100, top: 200 });
});

it('puts the marks’ numbers side by side over one another’s extents', () => {
  expect(numberPlaces([100, 300], 16, 1000)).toEqual([100, 300]);
  const [a, b, c] = numberPlaces([100, 98, 101], 16, 1000);
  expect([b < a, a < c, a - b, c - a]).toEqual([true, true, 18, 18]);
  expect(numberPlaces([999, 998], 16, 1000)).toEqual([974, 992]);
  // never over what is written there: beside it, on its nearer side
  expect(numberPlaces([105], 16, 1000, [90, 110])).toEqual([120]);
  expect(numberPlaces([95], 16, 1000, [90, 110, 60, 78])).toEqual([120]);
});
