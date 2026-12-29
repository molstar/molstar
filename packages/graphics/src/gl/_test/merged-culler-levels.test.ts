/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { getLevelSpreadLeast, getLevelSpreadMost } from '../renderable.js';
import { mayReachLevel } from '../renderable/merged-culler.js';

describe("the merged culls' predicted levels", () => {
  it.each([0, 0.5, 1])(
    'leave out no level an instance within a sphere is at by its distance spread by %s',
    (spread) => {
      // instances anywhere within a sphere, of the least, no and the most factor, about a level's ends
      const factors = [getLevelSpreadLeast(spread), 1, getLevelSpreadMost(spread)];
      const [min, max] = [100, 200];
      let reached = 0;
      let unspread = 0;
      for (let d = 40; d <= 300; d += 2.5) {
        for (const r of [0, 1, 5, 20]) {
          let held = false;
          for (let k = 0; k <= 20 && !held; ++k) {
            const t = d - r + (2 * r * k) / 20;
            for (const f of factors) if (t * f >= min && t * f <= max) held = true;
          }
          if (!held) continue;
          reached++;
          expect(mayReachLevel(d, r, min, max, spread), `d ${d} r ${r}`).toBe(true);
          // what the unspread range would leave out
          if (d + r < min || d - r > max) unspread++;
        }
      }
      expect(reached).toBeGreaterThan(0);
      if (spread > 0) expect(unspread).toBeGreaterThan(0);
      else expect(unspread).toBe(0);
    },
  );
});
