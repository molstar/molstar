/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Color } from '@molstar/core/util/color/color';
import { ColorNames } from '@molstar/core/util/color/names';
import { Hsl } from '@molstar/core/util/color/spaces/hsl';
import { Rgb } from '@molstar/core/util/color/spaces/rgb';

// The one reader of CSS colors as numbers (styles §1.1): what is drawn on a canvas, and what is decided by a color (a
// canvas's ink), read the same syntaxes. DOM-free.

/** A color as a number (`0xRRGGBB`) and its alpha (0..1). */
export type CssColor = readonly [color: number, alpha: number];

const byte = (v: number) => Math.max(0, Math.min(255, Math.round(v)));
const NumberRe = /^[+-]?(\d+\.?\d*|\.\d+)(e[+-]?\d+)?$/;

/** A channel: a number (0..255) or a percentage. */
function rgbChannel(s: string): number | undefined {
  const percent = s.endsWith('%');
  const n = percent ? s.slice(0, -1) : s;
  if (!NumberRe.test(n)) return undefined;
  return byte(percent ? (Number(n) * 255) / 100 : Number(n));
}

/** A `color(srgb …)` channel: a number (0..1), a percentage, or `none` (0). */
function srgbChannel(s: string): number | undefined {
  if (s === 'none') return 0;
  const percent = s.endsWith('%');
  const n = percent ? s.slice(0, -1) : s;
  return NumberRe.test(n) ? byte(Number(n) * (percent ? 2.55 : 255)) : undefined;
}

/** An alpha: a number (0..1) or a percentage; absent, 1. */
function alphaOf(s: string | undefined): number | undefined {
  if (s === undefined) return 1;
  const percent = s.endsWith('%');
  const n = percent ? s.slice(0, -1) : s;
  if (!NumberRe.test(n)) return undefined;
  return Math.max(0, Math.min(1, percent ? Number(n) / 100 : Number(n)));
}

/** A hue in degrees (`deg`, `turn`, `rad`, `grad` or a bare number). */
function hueOf(s: string): number | undefined {
  const m = /^(.*?)(deg|turn|rad|grad)?$/.exec(s);
  if (!m || !NumberRe.test(m[1])) return undefined;
  const v = Number(m[1]);
  const deg = m[2] === 'turn' ? v * 360 : m[2] === 'rad' ? (v * 180) / Math.PI : m[2] === 'grad' ? v * 0.9 : v;
  return ((deg % 360) + 360) % 360;
}

function fraction(s: string): number | undefined {
  const n = s.endsWith('%') ? s.slice(0, -1) : s;
  if (!NumberRe.test(n)) return undefined;
  return Math.max(0, Math.min(1, Number(n) / 100));
}

const hsl = Hsl();
const rgb = Rgb();

/**
 * A CSS color as a number and an alpha: `#rgb`, `#rgba`, `#rrggbb`, `#rrggbbaa`; `rgb()` / `rgba()` and `hsl()` /
 * `hsla()` (comma or space separated, channels as numbers or percentages, an alpha after `/` or as a fourth);
 * `color(srgb …)` (what a browser computes a `color-mix(in srgb, …)` to); a CSS color name; `transparent`. Undefined
 * otherwise (`oklch()`, `var()`, a system color: the browser's to resolve, `drawing.ts`).
 */
export function parseCssColor(text: string): CssColor | undefined {
  const t = text.trim().toLowerCase();
  if (t === 'transparent') return [0, 0];
  const hex = /^#([0-9a-f]{3,4}|[0-9a-f]{6}|[0-9a-f]{8})$/.exec(t)?.[1];
  if (hex) {
    const full = hex.length <= 4 ? [...hex].map((c) => c + c).join('') : hex;
    const alpha = full.length === 8 ? Number.parseInt(full.slice(6), 16) / 255 : 1;
    return [Number.parseInt(full.slice(0, 6), 16), alpha];
  }
  const fn = /^(rgba?|hsla?)\(\s*([^()]*?)\s*\)$/.exec(t);
  if (fn) {
    const [body, alphaPart] = fn[2].split(/\s*\/\s*/);
    const parts = body.split(/\s*,\s*|\s+/).filter(Boolean);
    if (alphaPart === undefined ? parts.length !== 3 && parts.length !== 4 : parts.length !== 3) return undefined;
    const alpha = alphaOf(alphaPart ?? parts[3]);
    if (alpha === undefined) return undefined;
    if (fn[1].startsWith('rgb')) {
      const r = rgbChannel(parts[0]);
      const g = rgbChannel(parts[1]);
      const b = rgbChannel(parts[2]);
      return r === undefined || g === undefined || b === undefined ? undefined : [(r << 16) | (g << 8) | b, alpha];
    }
    const h = hueOf(parts[0]);
    const s = fraction(parts[1]);
    const l = fraction(parts[2]);
    if (h === undefined || s === undefined || l === undefined) return undefined;
    hsl[0] = h;
    hsl[1] = s;
    hsl[2] = l;
    // Rounded per channel (`Hsl.toColor` truncates: 127.5 is 0x7f).
    Hsl.toRgb(rgb, hsl);
    return [(byte(rgb[0] * 255) << 16) | (byte(rgb[1] * 255) << 8) | byte(rgb[2] * 255), alpha];
  }
  const srgb = /^color\(\s*srgb\s+([^()/]+?)\s*(?:\/\s*([^()/]+?)\s*)?\)$/.exec(t);
  if (srgb) {
    const parts = srgb[1].split(/\s+/).map(srgbChannel);
    const alpha = alphaOf(srgb[2]);
    const [r, g, b] = parts;
    if (parts.length !== 3 || r === undefined || g === undefined || b === undefined || alpha === undefined)
      return undefined;
    return [(r << 16) | (g << 8) | b, alpha];
  }
  return Object.hasOwn(ColorNames, t) ? [ColorNames[t as keyof typeof ColorNames] as number, 1] : undefined;
}

/** `0xRRGGBB` as `#rrggbb`. */
export function colorHex(color: number): string {
  return Color.toHexStyle(Color(color & 0xffffff));
}

/** A color with its alpha as one number, `0xRRGGBBAA`. */
export function rgba32([color, alpha]: CssColor): number {
  return ((color << 8) | byte(alpha * 255)) >>> 0;
}
