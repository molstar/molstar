/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

/** The stops of a slider on a log scale across its range */
const LogSliderStops = 200;
/** The significant digits a log slider's values are rounded to */
const LogSliderDigits = 3;

/**
 * A slider over a number's range, in positions: the value itself on a linear scale, its logarithm on a log one, its
 * values then rounded to 3 significant digits
 */
export interface NumericSlider {
  readonly log: boolean;
  /** The positions' bounds and step */
  readonly min: number;
  readonly max: number;
  readonly step: number | undefined;
  position(value: number): number;
  value(position: number): number;
}

export interface NumericSliderRange {
  readonly min: number;
  readonly max: number;
  readonly step?: number;
  /** `log` spreads orders of magnitude evenly; linear for one that does not start above 0 */
  readonly scale?: 'linear' | 'log';
}

const LinearSlider = { log: false, position: (v: number) => v, value: (p: number) => p };

export function numericSlider({ min, max, step, scale }: NumericSliderRange): NumericSlider {
  if (scale !== 'log' || !(min > 0) || !(max > min)) return { ...LinearSlider, min, max, step };
  const lo = Math.log(min);
  const hi = Math.log(max);
  return {
    log: true,
    min: lo,
    max: hi,
    step: (hi - lo) / LogSliderStops,
    position: (v) => Math.log(Math.min(max, Math.max(min, v))),
    value: (position) => {
      const v = parseFloat(Math.exp(position).toPrecision(LogSliderDigits));
      return Math.min(max, Math.max(min, v));
    },
  };
}
