/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The units a map's values are written in (viewer › Volume): σ from the mean, or the values' own.

import { fromSigma, type LevelUnit, sigmaOf } from '@molstar/struct-plugin/features/volume/units';
import { AbsoluteUnit, numberText, type ValueStats, type ValueUnit } from '@molstar/ui/components/histogram/histogram';

/** How a map's values are shown and typed. */
export type { LevelUnit };

export { fromSigma, sigmaOf };

/** σ from the mean, two decimals: "1.50 σ". */
export const SigmaUnit: ValueUnit<'sigma'> = {
  id: 'sigma',
  label: 'σ',
  title: 'σ from the mean',
  text: (v, stats) => `${numberText(sigmaOf(v, stats).toFixed(2))} σ`,
  number: (v, stats) => Number(sigmaOf(v, stats).toFixed(2)),
};

/** The units of a map's controls: σ first. */
export const LevelUnits: readonly ValueUnit<LevelUnit>[] = [SigmaUnit, AbsoluteUnit];

/** A value with its unit: "1.50 σ", "0.0734". */
export function levelText(unit: LevelUnit, value: number, stats: ValueStats): string {
  return (unit === 'sigma' ? SigmaUnit : AbsoluteUnit).text(value, stats);
}
