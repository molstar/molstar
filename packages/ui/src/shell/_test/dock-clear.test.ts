/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { ClearGapPx, clearShift } from '../dock-clear.js';

// The guides' shift off the stage's chrome (docking L3), pure.

const R = (x: number, y: number, width: number, height: number) => ({ x, y, width, height });
const Area = R(0, 0, 800, 600);

describe('clearShift', () => {
  it('none for guides already clear', () => {
    expect(clearShift([R(100, 100, 32, 32)], [R(300, 10, 100, 40)], Area)).toBeUndefined();
  });

  it('the shortest way off a control, with the gap kept', () => {
    const chip = R(90, 90, 100, 20);
    const s = clearShift([R(100, 100, 32, 32)], [chip], Area)!;
    const g = R(100 + s.dx, 100 + s.dy, 32, 32);
    expect(
      g.y >= chip.y + chip.height + ClearGapPx ||
        g.y + 32 <= chip.y - ClearGapPx ||
        g.x >= chip.x + chip.width + ClearGapPx ||
        g.x + 32 <= chip.x - ClearGapPx,
    ).toBe(true);
    expect(Math.abs(s.dx) + Math.abs(s.dy)).toBeLessThanOrEqual(60);
  });

  it('an edge guide slides along its edge only', () => {
    const s = clearShift([R(384, 560, 32, 32)], [R(300, 550, 200, 40)], Area, 'x')!;
    expect(s.dy).toBe(0);
    expect(s.dx).not.toBe(0);
  });

  it('never out of its area; nothing clears: it stays', () => {
    expect(clearShift([R(0, 0, 32, 32)], [R(-10, -10, 900, 700)], Area)).toBeUndefined();
  });
});

describe('clearShift: past several controls', () => {
  it('three chips 8 px apart in a row: past the last one, not onto the next', () => {
    const chips = [R(300, 556, 60, 36), R(368, 556, 60, 36), R(436, 556, 60, 36)];
    const guide = R(384, 560, 32, 32);
    const s = clearShift([guide], chips, R(0, 0, 1000, 600), 'x')!;
    expect(s).toBeDefined();
    const g = R(guide.x + s.dx, guide.y, 32, 32);
    for (const c of chips) expect(g.x + 32 <= c.x - ClearGapPx || g.x >= c.x + c.width + ClearGapPx).toBe(true);
  });

  it('both axes together: a corner that only a diagonal shift clears', () => {
    const wall = [R(100, 100, 100, 20), R(100, 124, 20, 100)];
    const s = clearShift([R(110, 110, 32, 32)], wall, R(0, 0, 400, 400))!;
    expect(s).toBeDefined();
  });
});
