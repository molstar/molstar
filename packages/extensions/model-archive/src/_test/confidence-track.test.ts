/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import {
  makeValuePaletteFunction,
  type ValuePaletteSpecDefaults,
  valuePalettePropsFromSpec,
} from '@molstar/core/util/color/value-palette-eval';
import { PlddtBands, plddtColor } from '../quality-assessment/plddt-bands.js';
import { ConfidenceColor } from '../struct/track.js';

// The confidence track's band and the 3D theme are one rule: a score is in a band when it is above the band's edge, so
// 90 is Confident, 70 Low and 50 Very low, in the sequence band as on the structure, the value itself unchanged.

const Defaults: ValuePaletteSpecDefaults = {
  categorical: {
    kind: 'categorical',
    colors: [],
    repeat_color_list: false,
    sort: 'none',
    sort_direction: 'ascending',
    case_insensitive: false,
    missing_color: null,
  },
  discrete: { kind: 'discrete', colors: [], reverse: false, mode: 'absolute', value_domain: [null, null] },
  continuous: {
    kind: 'continuous',
    colors: [],
    reverse: false,
    mode: 'normalized',
    value_domain: [0, 1],
    underflow_color: null,
    overflow_color: null,
  },
};

/** The track's binned palette through the value-palette function Seq*'s `binned` palette is built on (its construction). */
const { edges, colors } = ConfidenceColor.params.palette.params;
const ranges = colors.map(
  (c, i) => [Number.parseInt(c.slice(1), 16), edges[i], edges[i + 1]] as [number, number, number],
);
const palette = makeValuePaletteFunction(
  valuePalettePropsFromSpec({ kind: 'discrete', mode: 'absolute', colors: ranges, scale: 'linear' }, Defaults),
  [],
);
const binned = (score: number) => palette.at!({ value: score });

describe('the confidence track’s band edges', () => {
  it('a score at 90, 70 and 50, and either side of each, is in the band the 3D theme gives it', () => {
    for (const edge of [90, 70, 50]) {
      for (const score of [edge - 1, edge - 1e-6, edge, edge + 1e-6, edge + 1]) {
        expect(binned(score), `${score}`).toBe(plddtColor(score));
      }
    }
    for (const score of [0, 12.5, 49.99, 100]) expect(binned(score)).toBe(plddtColor(score));
  });

  it('the edges named: 90 is Confident, 70 is Low, 50 is Very low', () => {
    const colorOf = (label: string) => PlddtBands.find((b) => b.label === label)!.color;
    expect(binned(90)).toBe(colorOf('Confident'));
    expect(binned(70)).toBe(colorOf('Low'));
    expect(binned(50)).toBe(colorOf('Very low'));
  });
});
