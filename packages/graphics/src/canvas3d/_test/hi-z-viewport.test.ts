/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Vec2 } from '@molstar/core/math/linear-algebra';
import { Viewport } from '../camera/util.js';
import { getHiZLevelZeroInvSize, getHiZLevelZeroSize } from '../passes/hi-z-levels.js';

/** where the first level's far corner lands in the drawing buffer, in pixels (the shaders' `pos * uInvSize`) */
function farCorner(viewport: Viewport, buffer: { width: number; height: number }) {
  const size = getHiZLevelZeroSize(viewport.width, viewport.height);
  const inv = getHiZLevelZeroInvSize(Vec2(), viewport, buffer, size);
  return [size * inv[0] * buffer.width, size * inv[1] * buffer.height];
}

describe('the first occlusion level', () => {
  it('spans the whole drawing buffer where the viewport is the whole of it', () => {
    expect(farCorner(Viewport.create(0, 0, 1024, 768), { width: 1024, height: 768 })).toEqual([1024, 768]);
  });

  it('spans the viewport alone where it is a frame of the drawing buffer (a panel docked beside it)', () => {
    // the levels test a sphere's rectangle in [0, 1] of the viewport (`occludedIn`): the first level must cover it
    // alone, not the drawing buffer, or what is tested reads the depth of another part of the screen
    const [x, y] = farCorner(Viewport.create(0, 0, 645, 768), { width: 1024, height: 768 });
    expect(x).toBeCloseTo(645, 6);
    expect(y).toBeCloseTo(768, 6);
    const [x2, y2] = farCorner(Viewport.create(100, 50, 400, 300), { width: 1024, height: 768 });
    expect(x2).toBeCloseTo(400, 6);
    expect(y2).toBeCloseTo(300, 6);
  });
});
