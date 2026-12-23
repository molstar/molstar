/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { formatValue } from './string-format.js';

/** The `,.Nf` spec strings (N 0 to 6) as constants: no template string per call, and `formatValue` parses each once. */
const GenomicSpecs = [',.0f', ',.1f', ',.2f', ',.3f', ',.4f', ',.5f', ',.6f'];

/**
 * A genomic position or length in bases, in the unit a ruler's tick step chooses: bases below a step of 1,000 (the
 * number grouped, `7,668,402`), kilobases below a step of 10,000 (`7,668 kb`), else megabases with the decimals the
 * step needs (`7.67 Mb` at a step of 10,000, `7.5 Mb` at 500,000, `8 Mb` at 1,000,000). The labels of one step share
 * one unit and one count of decimals, so a ruler reads evenly.
 */
export function formatGenomic(n: number, step: number): string {
  const s = Math.abs(step);
  const unit = s < 1e3 ? 1 : s < 1e4 ? 1e3 : 1e6;
  const decimals = unit === 1e6 ? Math.max(0, 6 - Math.floor(Math.log10(s) + 1e-9)) : 0;
  const v = n / unit;
  // a value that rounds to zero prints unsigned (never `-0`)
  const shown = Number(v.toFixed(decimals)) === 0 ? 0 : v;
  return (
    formatValue(String(shown), GenomicSpecs[decimals] ?? `,.${decimals}f`) +
    (unit === 1 ? '' : unit === 1e3 ? ' kb' : ' Mb')
  );
}
