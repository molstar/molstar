/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { OcclusionPyramid } from './cell-cull.js';

/**
 * The levels a view was last culled against, and whether that cull holds for the levels there are now. A frame's are of
 * the frame before, at first of something else than it shows, so they leave out what only it shows. While the same is
 * shown (`OcclusionPyramid.now`) the cull holds once made against settled levels (`OcclusionPyramid.isSettled`), or once
 * a second phase found in the frame what the first left out (`complete`)
 */
export function createCulledAgainst() {
  let hasLevels = false;
  let version = -1;
  let now = -1;
  let isFinal = false;
  return {
    /** whether the last cull, of the same view and data, holds for `pyramid` (none: tested against none) */
    holds: (pyramid: OcclusionPyramid | undefined) =>
      pyramid && hasLevels ? pyramid.now === now && isFinal : !pyramid && !hasLevels,
    /**
     * whether `pyramid` is the last cull's, no other build: a first phase again leaves out the same (several objects of
     * one cull in a frame, or its levels served again). What a second phase finds is not in it: holds only while that
     * is to come, or where there is none
     */
    isLast: (pyramid: OcclusionPyramid | undefined) =>
      !!pyramid && hasLevels && pyramid.version === version && pyramid.now === now,
    /** culled against `pyramid` */
    set(pyramid: OcclusionPyramid | undefined) {
      hasLevels = !!pyramid;
      isFinal = !!pyramid?.isSettled;
      version = pyramid ? pyramid.version : -1;
      now = pyramid ? pyramid.now : -1;
    },
    /** the last cull's second phase ran, against the frame's own depth: nothing in view left out */
    complete() {
      isFinal = true;
    },
  };
}
