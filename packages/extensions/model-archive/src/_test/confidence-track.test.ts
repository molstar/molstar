/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { PlddtBands, plddtColor } from '../quality-assessment/plddt-bands.js';
import { ConfidenceColor, confidenceValue } from '../struct/track.js';

// The confidence track's band and the 3D theme are one rule: a score is in a band when it is above the band's edge, so
// 90 is Confident, 70 Low and 50 Very low, in the sequence band as on the structure.

/** Seq*'s binned palette as the engine reads it: closed ranges, the highest taking a shared edge. */
function binned(value: number): number {
  const { edges, colors } = ConfidenceColor.params.palette.params;
  for (let i = colors.length - 1; i >= 0; i--) {
    if (edges[i] <= value && value <= edges[i + 1]) return Number.parseInt(colors[i].slice(1), 16);
  }
  throw new Error(`no bin for ${value}`);
}

describe('the confidence track’s band edges', () => {
  it('a score at 90, 70 and 50, and either side of each, is in the band the 3D theme gives it', () => {
    for (const edge of [90, 70, 50]) {
      for (const score of [edge - 1, edge - 1e-6, edge, edge + 1e-6, edge + 1]) {
        expect(binned(confidenceValue(score)), `${score}`).toBe(plddtColor(score));
      }
    }
    for (const score of [0, 12.5, 49.99, 100]) expect(binned(confidenceValue(score))).toBe(plddtColor(score));
  });

  it('the edges named: 90 is Confident, 70 is Low, 50 is Very low', () => {
    const colorOf = (label: string) => PlddtBands.find((b) => b.label === label)!.color;
    expect(binned(confidenceValue(90))).toBe(colorOf('Confident'));
    expect(binned(confidenceValue(70))).toBe(colorOf('Low'));
    expect(binned(confidenceValue(50))).toBe(colorOf('Very low'));
  });

  it('a score off an edge is its own value, and an edge one step below it', () => {
    expect(confidenceValue(85.5)).toBe(85.5);
    for (const edge of [90, 70, 50]) {
      expect(confidenceValue(edge)).toBeLessThan(edge);
      expect(edge - confidenceValue(edge)).toBeLessThan(1e-9);
    }
  });
});
