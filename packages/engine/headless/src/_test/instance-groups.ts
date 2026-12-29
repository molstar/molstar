/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { MergedCullerLimits } from '@molstar/graphics/gl/renderable/merged-culler';
import { onTestFinished } from 'vitest';

/** The instances of the test's merged objects tested by groups first, as those of millions are, from `least` on */
export function cullByGroups(least = 1) {
  const { groupedInstances } = MergedCullerLimits;
  onTestFinished(() => {
    MergedCullerLimits.groupedInstances = groupedInstances;
  });
  MergedCullerLimits.groupedInstances = least;
}
