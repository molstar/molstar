/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { formatValue } from './string-format.js';

/** `n` to `d` decimals. */
export function round(n: number, d: number) {
  const f = Math.pow(10, d);
  return Math.round(f * n) / f;
}

/**
 * Determine the number of digits in a floating point number
 * Find a number M such that round(M * v) - M * v <= delta.
 * If no such M exists, return -1.
 */
export function getMantissaMultiplier(v: number, maxDigits: number, delta: number) {
  let m = 1,
    i;
  for (i = 0; i < maxDigits; i++) {
    const mv = m * v;
    if (Math.abs(Math.round(mv) - mv) <= delta) return i;
    m *= 10;
  }
  return -1;
}

export function integerDigitCount(v: number, delta: number) {
  const f = Math.abs(v);
  if (f < delta) return 0;
  return Math.floor(Math.log10(Math.abs(v))) + 1;
}

/**
 * Determine the maximum number of digits in a floating point array.
 * Find a number M such that round(M * v) - M * v <= delta.
 * If no such M exists, return -1.
 */
export function getArrayDigitCount(xs: ArrayLike<number>, maxDigits: number, delta: number) {
  let mantissaDigits = 1;
  let integerDigits = 0;
  for (let i = 0, _i = xs.length; i < _i; i++) {
    if (mantissaDigits >= 0) {
      const t = getMantissaMultiplier(xs[i], maxDigits, delta);
      if (t < 0) mantissaDigits = -1;
      else if (t > mantissaDigits) mantissaDigits = t;
    }
    const abs = Math.abs(xs[i]);
    if (abs > delta) {
      const d = Math.floor(Math.log10(Math.abs(abs))) + 1;
      if (d > integerDigits) integerDigits = d;
    }
  }
  return { mantissaDigits, integerDigits };
}

export function isInteger(s: string) {
  s = s.trim();
  const n = parseInt(s, 10);
  return Number.isNaN(n) ? false : n.toString() === s;
}

export function getPrecision(v: number) {
  if (!isFinite(v)) return 0;
  let e = 1;
  let p = 0;
  while (Math.round(v * e) / e !== v) {
    e *= 10;
    ++p;
  }
  return p;
}

export function toPrecision(v: number, precision: number) {
  return parseFloat(v.toPrecision(precision));
}

export function toFixed(v: number, fractionDigits: number) {
  return parseFloat(v.toFixed(fractionDigits));
}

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

/**
 * A float32's text: the shortest decimal that reads back to the same float32 bits (`Math.fround(Number(text)) === v`,
 * at most 9 significant digits), as JavaScript spells that decimal: `float32Text(Math.fround(0.6))` is `0.6`, not
 * `0.6000000238418579`. NaN, the infinities and 0 as `String` spells them, -0 as `-0`.
 *
 * At `p` digits the decimal that reads back, if any, is the nearest (`toExponential`) or one unit beside it in its last
 * digit: at a power of two the float32's rounding interval is twice as wide above as below, so the nearest may fall
 * outside it while its neighbour above is inside. Of those that read back, the nearest to `v`. An integer up to 2^24 is
 * exact and its own shortest text.
 */
export function float32Text(v: number): string {
  if (Object.is(v, -0)) return '-0';
  if (!Number.isFinite(v) || v === 0 || (Number.isInteger(v) && Math.abs(v) <= 0x1000000)) return String(v);
  return float32Scaled(v) ?? float32ByStrings(v);
}

/** 10^0 to 10^22, each exact as a float64. */
const Pow10 = (() => {
  const t = new Float64Array(23);
  for (let i = 0; i < 23; i++) t[i] = Number(`1e${i}`);
  return t;
})();

/**
 * `d × 10^e` for `|e| ≤ 22` in one rounding: `Number(\`${d}e${e}\`)` exactly when `d` is an integer below 2^53. The
 * table is never read at `-0` (a typed array's slow path in V8): `e` is negated only below zero.
 */
const times10 = (d: number, e: number) => (e >= 0 ? d * Pow10[e] : d / Pow10[-e]);
/** `a / 10^e` for `|e| ≤ 22` in one rounding. */
const over10 = (a: number, e: number) => (e >= 0 ? a / Pow10[e] : a * Pow10[-e]);

/**
 * `float32ByStrings`'s search with no string: the same `p`-digit decimal `m × 10^e` per step (`toExponential`'s, its
 * half rounded up, a carry to `10^p` taken as its exponent's), the same candidates in the same order, each the same
 * float64 (one rounding of an integer by an exact power of ten). Undefined where it cannot tell `toExponential`'s
 * choice from rounding error (a decimal half within 10^-6, a value next to a power of ten) or a power leaves the exact
 * table (below 10^-14, from 10^22): the string search then answers.
 */
function float32Scaled(v: number): string | undefined {
  const a = v < 0 ? -v : v;
  let E = Math.floor(Math.log10(a));
  if (E < -14 || E > 21) return undefined;
  const r = over10(a, E);
  if (r < 1) E--;
  else if (r >= 10) E++;
  if (E < -14 || E > 21) return undefined;
  const lead = over10(a, E);
  if (lead < 1 + 1e-9 || lead > 10 - 1e-8) return undefined;
  for (let p = 1; p <= 9; p++) {
    let e = E - (p - 1);
    const f = over10(a, e);
    const floor = Math.floor(f);
    const frac = f - floor;
    if (Math.abs(frac - 0.5) < 1e-6) return undefined;
    let m = frac > 0.5 ? floor + 1 : floor;
    if (m === Pow10[p]) {
      m = Pow10[p - 1];
      e++;
    }
    // the string search's order, `m, m - 1, m + 1` on the signed digits: on a magnitude `m, m + 1, m - 1` below zero
    const second = v < 0 ? m + 1 : m - 1;
    const third = v < 0 ? m - 1 : m + 1;
    let best = -1;
    let bestDistance = 0;
    for (let i = 0; i < 3; i++) {
      const x = times10(i === 0 ? m : i === 1 ? second : third, e);
      if (Math.fround(x) !== a) continue;
      const distance = Math.abs(x - a);
      if (best < 0 || distance < bestDistance) {
        best = x;
        bestDistance = distance;
      }
    }
    if (best >= 0) return String(v < 0 ? -best : best);
  }
  return undefined;
}

/** The search by `toExponential`'s strings (the rule above): every float32 `float32Scaled` leaves. */
function float32ByStrings(v: number): string {
  for (let p = 1; p <= 9; p++) {
    const [digits, exponent] = v.toExponential(p - 1).split('e');
    const m = Number(digits.replace('.', ''));
    const e = Number(exponent) - (p - 1);
    let best: number | undefined;
    for (const d of [m, m - 1, m + 1]) {
      const x = Number(`${d}e${e}`);
      if (Math.fround(x) === v && (best === undefined || Math.abs(x - v) < Math.abs(best - v))) best = x;
    }
    if (best !== undefined) return String(best);
  }
  return String(v);
}

/** How `formatCount` writes a count. */
export interface FormatCountOptions {
  /** `exact`: the locale's separators (`24,512`); `short`: compact notation (`24.5K`). Default `exact`. */
  style?: 'exact' | 'short';
  /** A total the count is of: `1,000 of 24,512`, both parts in the style. */
  of?: number;
  /** An approximate count: prefixed with `≈`. */
  estimate?: boolean;
  /** A BCP 47 locale. Default `en-US` (the packages' words are English). */
  locale?: string;
}

const CountFormats = new Map<string, Intl.NumberFormat>();

function countFormat(locale: string, style: 'exact' | 'short'): Intl.NumberFormat {
  const key = `${style}|${locale}`;
  let f = CountFormats.get(key);
  if (!f) {
    f =
      style === 'short'
        ? new Intl.NumberFormat(locale, { notation: 'compact', compactDisplay: 'short', maximumFractionDigits: 1 })
        : new Intl.NumberFormat(locale);
    CountFormats.set(key, f);
  }
  return f;
}

/**
 * A count in words, the one way a tree, a table, a legend and a status line say it: `24,512` (exact, the locale's
 * separators), `24.5K` (short, `Intl.NumberFormat`'s compact notation), `1,000 of 24,512` (`of`), `≈24,512`
 * (`estimate`). A non-finite or negative count is written as `Intl` writes it (`∞`, `NaN`, `-5`). Formatters are
 * cached per locale and style.
 */
export function formatCount(n: number, options?: FormatCountOptions): string {
  const f = countFormat(options?.locale ?? 'en-US', options?.style ?? 'exact');
  const text = options?.of === undefined ? f.format(n) : `${f.format(n)} of ${f.format(options.of)}`;
  return options?.estimate ? `≈${text}` : text;
}
