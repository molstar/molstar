/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { getGhostLevels, type LodLevelsValue } from '../renderable.js';

/** levels from each of `starts` to the next, each of `counts` indices */
function createLevels(starts: number[], counts: number[], own = true): LodLevelsValue {
  const value = starts.map((s, j) => [s, starts[j + 1] ?? Infinity, counts[j], 1, 1]);
  return Object.assign(value, { pixelSize: 1, ranges: true, own }) as unknown as LodLevelsValue;
}

describe("a clip ghost's levels", () => {
  it('are the coarsest without a far level', () => {
    expect(getGhostLevels(undefined)).toEqual({ near: 0, far: 0 });
    expect(getGhostLevels(createLevels([0, 10, 20], [30, 20, 10], false))).toEqual({ near: 2, far: 2 });
    expect(getGhostLevels(createLevels([0], [30]))).toEqual({ near: 0, far: 0 });
  });

  it('are the far level and the coarsest before it that is drawn anywhere', () => {
    expect(getGhostLevels(createLevels([0, 10, 20], [30, 20, 10]))).toEqual({ near: 1, far: 2 });
    // one that would start past the far start has no range
    expect(getGhostLevels(createLevels([0, 10, 10], [30, 20, 10]))).toEqual({ near: 0, far: 2 });
  });

  it('are of no draw near where another object draws it', () => {
    // a far octahedron alone, not standing in
    const levels = createLevels([0, 20], [0, 24]);
    expect(levels[getGhostLevels(levels).near][2]).toBe(0);
  });
});
