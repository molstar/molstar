/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The colors a web page has that a MolViewSpec document has not: `rgb()` and `hsl()`, read by the builder and written as
// hex. (No dependency on `@molstar/core`: the builder stands alone.)

const Css = /^(rgb|hsl)a?\(\s*([^()]*?)\s*\)$/i;
const Channel = /^([+-]?(?:\d+\.?\d*|\.\d+))(%|deg)?$/i;

/** `rgb(128, 80, 128)`, `rgb(50% 31% 50%)`, `hsl(300, 23%, 41%)` as hex; undefined for anything else, one not opaque too. */
export function hexOfCssColor(css: string): `#${string}` | undefined {
  const [, kind, inside] = Css.exec(css.trim()) ?? [];
  if (!kind) return undefined;
  const parts = inside.split(/\s*[,/]\s*|\s+/).map((p) => Channel.exec(p));
  if ((parts.length !== 3 && parts.length !== 4) || parts.some((p) => !p)) return undefined;
  const [a, b, c, alpha] = parts.map((p) => ({ value: Number(p![1]), unit: p![2] }));
  if (alpha && alpha.value !== (alpha.unit ? 100 : 1)) return undefined;
  const isRgb = kind.toLowerCase() === 'rgb';
  if (isRgb ? [a, b, c].some((p) => p.unit === 'deg') : a.unit === '%' || b.unit !== '%' || c.unit !== '%')
    return undefined;
  const rgb = isRgb
    ? [a, b, c].map(({ value, unit }) => (unit ? value * 2.55 : value))
    : rgbOfHsl(a.value, clamp(b.value, 100) / 100, clamp(c.value, 100) / 100);
  return `#${rgb.map((v) => Math.round(clamp(v, 255)).toString(16).padStart(2, '0')).join('')}`;
}

const clamp = (v: number, max: number) => Math.min(Math.max(v, 0), max);

function rgbOfHsl(h: number, s: number, l: number): number[] {
  const f = (n: number) => {
    const k = (((n + h / 30) % 12) + 12) % 12;
    return 255 * (l - s * Math.min(l, 1 - l) * Math.max(-1, Math.min(k - 3, 9 - k, 1)));
  };
  return [f(0), f(8), f(4)];
}

/** `params` with the CSS colors of its color params (`color`, `label_color`, `colors`, …) as hex; the same object with none. */
export function withHexColors<T>(params: T): T {
  if (!isPlain(params)) return params;
  let out: Record<string, unknown> | undefined;
  for (const [key, value] of Object.entries(params)) {
    // (`palette` is an object of its own, with its `colors`)
    const next = /colors?$/.test(key) ? hexIn(value) : isPlain(value) ? withHexColors(value) : value;
    if (next !== value) (out ??= { ...params })[key] = next;
  }
  return (out as T | undefined) ?? params;
}

const isPlain = (v: unknown): v is Record<string, unknown> => typeof v === 'object' && v !== null && !Array.isArray(v);

/** Every string in a color param's value: one, a list, a list of pairs, a map by name. */
function hexIn(value: unknown): unknown {
  if (typeof value === 'string') return hexOfCssColor(value) ?? value;
  if (Array.isArray(value)) {
    const out = value.map(hexIn);
    return out.some((v, i) => v !== value[i]) ? out : value;
  }
  if (!isPlain(value)) return value;
  const out = Object.entries(value).map(([k, v]) => [k, hexIn(v)] as const);
  return out.some(([k, v]) => v !== value[k]) ? Object.fromEntries(out) : value;
}
