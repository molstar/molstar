/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { expect } from 'vitest';
import type { FocusRing } from './focus-ring.js';

/** The ring drawn, whole and inset in its row; said for the record. */
export function expectWholeRing(list: string, r: FocusRing) {
  console.log(
    `ring in ${list}: ${r.style} ${r.width}px, offset ${r.offset}px, room to the clip ${r.room.toFixed(1)}px, ` +
      `row ${r.height}px (on "${r.on}")`,
  );
  expect(r.style).not.toBe('none');
  expect(r.width).toBeGreaterThan(0);
  expect(r.offset).toBeLessThanOrEqual(-r.width);
  expect(r.room).toBeGreaterThanOrEqual(0);
}
