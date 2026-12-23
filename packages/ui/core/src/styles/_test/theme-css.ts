/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { Color } from '@molstar/core/util/color/color';
import { Oklab } from '@molstar/core/util/color/spaces/oklab';
import { parseCssColor } from '../color.js';

// The foundations' tokens computed as a browser does (`var()`, `calc()` of a product, `color-mix()` in oklab and sRGB):
// what a token's color is in each theme, for the rules that hold between tokens.

const css = readFileSync(new URL('../foundations.css', import.meta.url), 'utf8').replace(/\/\*[\s\S]*?\*\//g, '');

/** The rules of a text: selectors, body, and the media query they are in. */
function rules(text: string, media = ''): { selectors: string[]; body: string; media: string }[] {
  const out: { selectors: string[]; body: string; media: string }[] = [];
  let from = 0;
  for (let i = text.indexOf('{'); i >= 0; i = text.indexOf('{', from)) {
    let end = i + 1;
    for (let depth = 1; depth > 0; end++) depth += text[end] === '{' ? 1 : text[end] === '}' ? -1 : 0;
    const head = text.slice(from, i).split(';').at(-1)!.trim();
    const body = text.slice(i + 1, end - 1);
    if (head.startsWith('@layer')) out.push(...rules(body, media));
    else if (head.startsWith('@')) out.push(...rules(body, head));
    else out.push({ selectors: head.split(',').map((s) => s.trim()), body, media });
    from = end;
  }
  return out;
}

const all = rules(css);

/** A theme's tokens as declared, in the cascade's order; `more`: the system asks for more contrast. */
export function themeTokens(theme: string, more = false): Record<string, string> {
  const out: Record<string, string> = {};
  for (const r of all) {
    if (r.media && !(more && r.media === '@media (prefers-contrast: more)')) continue;
    if (!r.selectors.some((s) => s === '[data-msui-theme]' || s === `[data-msui-theme="${theme}"]`)) continue;
    for (const m of r.body.matchAll(/(--msui-[\w-]+):\s*([^;]+);/g)) out[m[1]] = m[2].replace(/\s+/g, ' ');
  }
  return out;
}

const split = (args: string) => {
  const out = [''];
  let depth = 0;
  for (const c of args) {
    depth += c === '(' ? 1 : c === ')' ? -1 : 0;
    if (c === ',' && depth === 0) out.push('');
    else out[out.length - 1] += c;
  }
  return out.map((s) => s.trim());
};

/** The value with its `var()`s written out. */
function written(value: string, tokens: Record<string, string>): string {
  let v = value;
  while (v.includes('var(')) v = v.replace(/var\((--[\w-]+)\)/g, (_, n: string) => tokens[n] ?? 'unset');
  return v;
}

function color(v: string): Color {
  const mix = /^color-mix\(in (oklab|srgb), (.*)\)$/.exec(v);
  if (!mix) {
    const c = parseCssColor(v);
    if (!c) throw new Error(`no color: ${v}`);
    return Color(c[0]);
  }
  const [a, b] = split(mix[2]);
  const part = /^(.*\S) (?:([\d.]+)%|calc\(([\d.]+) \* ([\d.]+)%\))$/;
  const [first, second] = [part.exec(a), part.exec(b)];
  const share = (m: RegExpExecArray) => (m[2] ? Number(m[2]) : Number(m[3]) * Number(m[4])) / 100;
  const t = second ? share(second) : 1 - share(first!);
  const [from, to] = [color(first?.[1] ?? a), color(second?.[1] ?? b)];
  return mix[1] === 'oklab' ? Oklab.interpolateColors(from, to, t) : Color.interpolate(from, to, t);
}

/** A token's color in a theme. */
export function tokenColor(name: string, tokens: Record<string, string>): Color {
  return color(written(tokens[name], tokens));
}
