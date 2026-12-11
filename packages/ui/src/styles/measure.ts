/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { textWidth } from '../components/segmented/fits.js';

// Text measured without a layout (styles §10, A middle cut): one 2D canvas context, widths cached per type size and
// string; headless (no canvas), a per-size average advance.

/** A type size (styles §2): `--msui-text-xs` to `--msui-text-lg`. */
export type TextToken = 'xs' | 'sm' | 'md' | 'lg';

/** The sizes (px) when the page gives none (headless, or before the foundations load). */
const TokenPx: Record<TextToken, number> = { xs: 11, sm: 12, md: 14, lg: 16 };
/** A character's average advance, in ems, headless: a proportional sans's. */
const AverageAdvance = 0.55;
/** The most widths kept: a line, a breadcrumb, a legend. */
export const MeasureCacheMax = 2000;

const widths = new Map<string, number>();
const fonts = new Map<TextToken, string>();
let context: OffscreenCanvasRenderingContext2D | null | undefined;

/** The canvas font of a size: the page's (its foundations' size and face, read once a size), else the defaults. */
function fontOf(token: TextToken): string {
  let font = fonts.get(token);
  if (font === undefined) {
    const css = typeof document === 'undefined' ? undefined : getComputedStyle(document.documentElement);
    const size = css?.getPropertyValue(`--msui-text-${token}`).trim() || `${TokenPx[token]}px`;
    font = `${size} ${css?.getPropertyValue('--msui-font-sans').trim() || 'sans-serif'}`;
    fonts.set(token, font);
  }
  return font;
}

/**
 * The width (px) of `text` drawn at a type size, measured by one 2D canvas context and cached (at most
 * `MeasureCacheMax` entries, the oldest dropped first); headless, its characters (`textWidth`: a wide one two) times a
 * per-size average advance. No layout is read.
 */
export function measureText(text: string, token: TextToken = 'sm'): number {
  const key = `${token}\u0000${text}`;
  let w = widths.get(key);
  if (w !== undefined) return w;
  if (context === undefined)
    context = typeof OffscreenCanvas === 'undefined' ? null : new OffscreenCanvas(1, 1).getContext('2d');
  if (context) {
    context.font = fontOf(token);
    w = context.measureText(text).width;
  } else w = textWidth(text) * TokenPx[token] * AverageAdvance;
  if (widths.size >= MeasureCacheMax) widths.delete(widths.keys().next().value as string);
  widths.set(key, w);
  return w;
}

/** How many widths are kept now (at most `MeasureCacheMax`). */
export function measuredCount(): number {
  return widths.size;
}
