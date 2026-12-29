/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { getBand, getBandsUnion } from '../paged-cull.js';
import { VisualBands } from '../../../repr/visual-bands.js';

describe('a cull of several objects', () => {
  const [least, most] = getBand(undefined);
  const { BehindCamera, Never } = VisualBands;

  it('takes their ranges together', () => {
    // a cartoon that stays on, its fallbacks from ball & stick on
    expect(
      getBandsUnion([
        [100, 300],
        [BehindCamera, 300],
      ]),
    ).toEqual([BehindCamera, 300]);
    // no most where one has none
    expect(
      getBandsUnion([
        [10, 20],
        [30, 0],
      ]),
    ).toEqual([10, most]);
    expect(getBandsUnion([[10, 20], undefined])).toEqual([least, most]);
  });

  it('leaves out a range never reached, unless all are', () => {
    const never = [Never[0], Never[1]] as const;
    expect(getBandsUnion([never, [10, 20]])).toEqual([10, 20]);
    const [min] = getBandsUnion([never, never]);
    expect(min).toBeGreaterThanOrEqual(most);
    expect(getBand(getBandsUnion([never]))).toEqual(getBandsUnion([never]));
  });
});
