/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The four pLDDT confidence bands of AlphaFold DB, one definition for the 3D color theme, the confidence track and
// the PAE plot's strip and legend.

/** The color of a residue without a score. */
export const PlddtNoScore = 0xaaaaaa;

/** From the most confident down: a score above `above` is in the band (the first band that takes it). */
export const PlddtBands = [
  { label: 'Very high', range: '> 90', above: 90, color: 0x0053d6 },
  { label: 'Confident', range: '70–90', above: 70, color: 0x65cbf3 },
  { label: 'Low', range: '50–70', above: 50, color: 0xffdb13 },
  { label: 'Very low', range: '< 50', above: Number.NEGATIVE_INFINITY, color: 0xff7d45 },
] as const;

/** The band color of a score (0–100); `PlddtNoScore` for none (NaN or negative). */
export function plddtColor(score: number): number {
  if (!(score >= 0)) return PlddtNoScore;
  const band = PlddtBands.find((b) => score > b.above);
  return (band ?? PlddtBands[PlddtBands.length - 1]).color;
}
