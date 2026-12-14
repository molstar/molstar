/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ValueCell } from '@molstar/core/util';
import type { LodLevelsValue } from '../renderable.js';

// The merge key's part of a member's levels of detail (`merged.ts`, `getMergeKey`): what members of other levels'
// ranges keep apart, their scales not.

/**
 * The part of the merge key of `lodLevels`, a member's levels (`getMergeKey`): their ranges and pixel size (and whether
 * ranges of indices, a mesh's), not their scales (per member, in the segment data)
 */
export function getMergeLodKey(lodLevels: ValueCell<unknown> | undefined) {
  const levels = lodLevels?.ref.value as LodLevelsValue | undefined;
  return (
    `lod${levels?.pixelSize ? `px${levels.pixelSize}` : ''}${levels?.ranges ? `r${levels.fade ?? 0}` : ''}:` +
    (levels ? levels.map((l) => `${l[0]},${l[1]}`).join(';') : '')
  );
}

/**
 * `key` (`getMergeKey`) with the levels `lodLevels` in place of its own (its last part, `computeMergeKey`): the key of
 * a member of the values `key` is of with levels of its own
 */
export function withMergeLodKey(key: string, lodLevels: ValueCell<unknown> | undefined) {
  const i = key.lastIndexOf('|lod');
  return `${i < 0 ? key : key.slice(0, i)}|${getMergeLodKey(lodLevels)}`;
}
