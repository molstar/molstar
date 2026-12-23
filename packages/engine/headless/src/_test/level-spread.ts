/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Vec3 } from '@molstar/core/math/linear-algebra';
import { getLevelSpread } from '@molstar/graphics/gl/renderable';

/** the middle of an eighth of an Å (what the spread hashes), so a float32 is in the same one */
const eighth = (v: number) => (Math.floor(v * 8) + 0.5) / 8;

/**
 * Placements close to `at` (within 0.3 Å in x and y) about a center, all of a factor on their distances within `most`
 * of 1 (`LevelSpread`): instances that change level where a level starts, with the spread and without it (WebGL1)
 */
export function getUnspreadPlacements(at: readonly Vec3[], most = 5e-4) {
  for (let n = 0; n < 64 ** 3; ++n) {
    const center = Vec3.create(n % 64, Math.floor(n / 64) % 64, Math.floor(n / 4096));
    const placed: Vec3[] = [];
    for (const a of at) {
      let best = most;
      let found: Vec3 | undefined;
      for (let i = 0; i < 25; ++i) {
        const x = eighth(center[0] + a[0] + ((i % 5) - 2) / 8);
        const y = eighth(center[1] + a[1] + (Math.floor(i / 5) - 2) / 8);
        const z = eighth(center[2] + a[2]);
        const off = Math.abs(getLevelSpread(x, y, z) - 1);
        if (off > best) continue;
        best = off;
        found = Vec3.create(x, y, z);
      }
      if (!found) break;
      placed.push(found);
    }
    if (placed.length === at.length) return { center, placed };
  }
  throw new Error('no placements found');
}
