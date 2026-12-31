/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { ComputeContext } from '@molstar/graphics/gl/compute';
import { getPoseSetStats } from '@molstar/graphics/gl/compute/pose-sets';

/**
 * The sets of poses of `compute` made from here on (`getPoseSetStats`): the worker's context may hold what the files
 * before left in it, and which these are differs by run
 */
export function watchPoseSets(compute: ComputeContext) {
  const held = getPoseSetStats(compute).length;
  return () => getPoseSetStats(compute).slice(held);
}
