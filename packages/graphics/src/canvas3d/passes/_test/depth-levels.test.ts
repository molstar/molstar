/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { SsaoMaxDepthLevels } from '../../../gl/webgl/shader/ssao.frag.js';
import { DepthLevels, MaxDepthLevels } from '../depth-levels.js';

describe('a depth pyramid in one texture (`DepthLevels.layout`)', () => {
  it('lays the levels in a row of the first level height, each at the first row', () => {
    const top = DepthLevels.layout(100, 60, MaxDepthLevels, false);
    expect(top.rects).toEqual([
      [0, 0, 50, 30],
      [50, 0, 25, 15],
      [75, 0, 12, 7],
      [87, 0, 6, 3],
      [93, 0, 3, 1],
    ]);
    expect([top.width, top.height]).toEqual([96, 30]);
    // WebGL: rows from the bottom, the levels at the row's top all the same
    const bottom = DepthLevels.layout(100, 60, MaxDepthLevels, true);
    expect(bottom.rects.map((r) => r[1])).toEqual([0, 15, 23, 27, 29]);
  });

  it('stops at a texel a side, or at the most levels asked for', () => {
    expect(DepthLevels.layout(4096, 4096, MaxDepthLevels, false).rects).toHaveLength(MaxDepthLevels);
    expect(DepthLevels.layout(4096, 4096, 3, false).rects).toHaveLength(3);
    expect(DepthLevels.layout(1, 1, MaxDepthLevels, false)).toEqual({ width: 1, height: 1, rects: [] });
  });

  it('the GLSL program loops over as many rectangles as the uniforms hold', () => {
    expect(SsaoMaxDepthLevels).toBe(MaxDepthLevels);
  });
});
