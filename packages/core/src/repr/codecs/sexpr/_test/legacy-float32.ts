/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `float32Text` as it was before its digits were found without string round trips: the tests' oracle for its output,
// byte for byte (util/number.ts states the rule).

export function legacyFloat32Text(v: number): string {
  if (Object.is(v, -0)) return '-0';
  if (!Number.isFinite(v) || v === 0 || (Number.isInteger(v) && Math.abs(v) <= 0x1000000)) return String(v);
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
