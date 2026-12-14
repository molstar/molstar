/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { capSurfaceLevels, getSurfaceMaxGrid } from '../target/surface-levels.js';

describe("a target surface's coarsest grid", () => {
  it('is its thinnest half extent out by the radius, whatever way it lies', () => {
    // a slab of 20 by 12 by 4 Å, turned
    const positions: number[] = [];
    const [c, s] = [Math.cos(0.7), Math.sin(0.7)];
    for (let x = -10; x <= 10; x += 2) {
      for (let y = -6; y <= 6; y += 2) {
        for (let z = -2; z <= 2; z += 2) positions.push(x * c - z * s, y, x * s + z * c);
      }
    }
    expect(getSurfaceMaxGrid(positions, 1.5)).toBeCloseTo(3.5, 1);
    // a ball's: its radius
    const ball: number[] = [];
    for (let x = -8; x <= 8; x += 2) {
      for (let y = -8; y <= 8; y += 2) {
        for (let z = -8; z <= 8; z += 2) if (x * x + y * y + z * z <= 64) ball.push(x, y, z);
      }
    }
    expect(getSurfaceMaxGrid(ball, 1.5)).toBeGreaterThan(8);
    // of two points or fewer: the radius
    expect(getSurfaceMaxGrid([0, 0, 0, 5, 0, 0], 1.5)).toBe(1.5);
  });

  it('caps the levels of a coarser grid at the coarsest within it, their ranges kept', () => {
    const levels = [1, 2, 4, 8].map((resolution, j) => ({ resolution, lodRange: [j, j + 1] as const }));
    // every grid within: the levels themselves
    expect(capSurfaceLevels(levels, 9)).toBe(levels);
    const capped = capSurfaceLevels(levels, 4.6);
    expect(capped.map((l) => l.resolution)).toEqual([1, 2, 4, 4]);
    expect(capped.map((l) => l.lodRange)).toEqual(levels.map((l) => l.lodRange));
    expect(capped[0]).toBe(levels[0]);
    // none within: the finest for all
    expect(capSurfaceLevels(levels, 0.5).map((l) => l.resolution)).toEqual([1, 1, 1, 1]);
  });
});
