/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { SphereRasterVisibilityBytes } from '../sphere-raster.js';
import { getSphereRasterVisibilitySize } from '../sphere-raster-pass.js';

// The visibility buffer is sized from whole pixels: a fractional view (a frame at a pixel ratio of 1.7) sized it by a
// fraction of a byte, and every frame's buffer range was invalid (canvas.md §1).

describe("the sphere raster's visibility buffer", () => {
  it('is sized from whole pixels for a fractional view, its rows as wide', () => {
    const size = getSphereRasterVisibilitySize(217.6, 140.25);
    expect(size).toEqual({ width: 218, height: 141, bytes: 218 * 141 * SphereRasterVisibilityBytes });
    expect(Number.isInteger(size.bytes)).toBe(true);
  });

  it('keeps a whole view as it is', () => {
    expect(getSphereRasterVisibilitySize(640, 480).bytes).toBe(640 * 480 * SphereRasterVisibilityBytes);
  });
});
