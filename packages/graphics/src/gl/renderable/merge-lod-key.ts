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
 * ranges of indices, a mesh's), their band's mode and `fadeBy`, not their scales (per member, in the segment data); levels by size on screen of items
 * drawn as quads their pixel size only
 */
export function getMergeLodKey(lodLevels: ValueCell<unknown> | undefined) {
  const levels = lodLevels?.ref.value as LodLevelsValue | undefined;
  // a band's mode and by what its share is taken, where not the defaults: one per object (its draws' `uLodFade`,
  // `dLevelBand`), so members of others apart
  const band =
    (levels?.fadeMode ?? 'dither') !== 'dither' || (levels?.fadeBy ?? 'instance') !== 'instance'
      ? `f${levels?.fadeMode ?? 'dither'}/${levels?.fadeBy ?? 'instance'}`
      : '';
  const least = levels?.minPixels ? `m${levels.minPixels}` : '';
  // items drawn as quads by size on screen: each member's own ranges (the merged object's segment data, its cull by
  // all members' together, `Merged.cullLevels`), so not part of the key
  if (levels && (levels.pixelSize ?? 0) > 0 && !levels.ranges) return `lodpx${levels.pixelSize}${band}${least}:own`;
  // ranges of each member's own starts (`LodLevelsValue.own`): their count alone
  if (levels?.ranges && levels.own)
    return `lodpx${levels.pixelSize ?? 0}r${levels.fade ?? 0}${band}:own${levels.length}`;
  return (
    `lod${levels?.pixelSize ? `px${levels.pixelSize}` : ''}${levels?.ranges ? `r${levels.fade ?? 0}` : ''}${band}:` +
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
