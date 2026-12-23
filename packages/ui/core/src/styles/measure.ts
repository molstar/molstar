/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Text measured without a layout (styles §10, A middle cut): one 2D canvas context, widths cached per font and string
// (the least recently used dropped first); headless, a per-size average advance.

import { ThemeAttribute } from './theme.js';

/** East Asian Wide and Fullwidth ranges (Hangul Jamo, CJK and its punctuation, Hangul, compatibility, fullwidth forms). */
const Wide =
  /[\u1100-\u115f\u2e80-\u303e\u3041-\u33ff\u3400-\u4dbf\u4e00-\u9fff\ua000-\ua4cf\uac00-\ud7a3\uf900-\ufaff\ufe30-\ufe4f\uff00-\uff60\uffe0-\uffe6\u{20000}-\u{3fffd}]/u;
const Emoji = /\p{Extended_Pictographic}|\p{Regional_Indicator}/u;
const graphemes = typeof Intl !== 'undefined' && 'Segmenter' in Intl ? new Intl.Segmenter() : undefined;

/**
 * A name's width in characters as a line of text draws it: a grapheme a character (a combining mark or an emoji's
 * joined parts are not more), a wide one two (CJK, fullwidth forms, emoji). Why not `length`: it counts UTF-16 units,
 * so an emoji was two and "表示" two where it draws four.
 */
export function textWidth(text: string): number {
  const parts = graphemes ? [...graphemes.segment(text)].map((g) => g.segment) : [...text];
  let width = 0;
  for (const g of parts) width += Wide.test(g) || Emoji.test(g) ? 2 : 1;
  return width;
}

/** A type size (styles §2): `--msui-text-xs` to `--msui-text-lg`. */
export type TypeSize = 'xs' | 'sm' | 'md' | 'lg';

/** The sizes (px) when the page gives none (headless, or before the foundations load). */
const SizePx: Record<TypeSize, number> = { xs: 11, sm: 12, md: 14, lg: 16 };
/** A character's average advance, in ems, headless: a proportional sans's. */
const AverageAdvance = 0.55;
/** The most widths kept: a line, a breadcrumb, a legend. */
export const MeasureCacheMax = 2000;

const widths = new Map<string, number>();
/** Each theme root's fonts by size, read from its tokens once and kept until `forgetFonts`. */
const fonts = new WeakMap<object, Map<TypeSize, string>>();
const NoRoot = {};
let context: Pick<OffscreenCanvasRenderingContext2D, 'font' | 'measureText'> | null | undefined;

/**
 * The root whose tokens `at` is drawn with: its theme root (`data-msui-theme`), in a shadow root without one the
 * shadow root's host (its style sheets declare the tokens on `:host`, never on the page), else the page's root.
 */
function rootOf(at: Element | undefined): object {
  return (
    at?.closest(`[${ThemeAttribute}]`) ??
    (at?.getRootNode() as Partial<ShadowRoot> | undefined)?.host ??
    (typeof document === 'undefined' ? undefined : document.documentElement) ??
    NoRoot
  );
}

/** The canvas font of a size at a theme root: its tokens' size and face, read once a root until forgotten. */
function fontOf(size: TypeSize, at: Element | undefined): string {
  const root = rootOf(at);
  let byRoot = fonts.get(root);
  if (!byRoot) fonts.set(root, (byRoot = new Map()));
  let font = byRoot.get(size);
  if (font === undefined) {
    const css = root === NoRoot ? undefined : getComputedStyle(root as Element);
    const px = css?.getPropertyValue(`--msui-text-${size}`).trim() || `${SizePx[size]}px`;
    font = `${px} ${css?.getPropertyValue('--msui-font-sans').trim() || 'sans-serif'}`;
    byRoot.set(size, font);
  }
  return font;
}

/**
 * Forgets the fonts read at `at`'s theme root (the page's root without one): read again at the next measure. A host
 * calls it once a layout write (a theme switch changes the tokens), never a frame.
 */
export function forgetFonts(at?: Element): void {
  fonts.delete(rootOf(at));
}

function measured(text: string, font: string, size: TypeSize): number {
  if (context === undefined)
    context = typeof OffscreenCanvas === 'undefined' ? null : new OffscreenCanvas(1, 1).getContext('2d');
  if (!context) return textWidth(text) * SizePx[size] * AverageAdvance;
  context.font = font;
  return context.measureText(text).width;
}

/**
 * The width (px) of `text` drawn at a type size, in the theme `at` sits in (default the page's), measured by one 2D
 * canvas context and cached (at most `MeasureCacheMax` entries; a hit is the most recent, the least recent dropped
 * first); headless, its characters (`textWidth`: a wide one two) times a per-size average advance. No layout is read.
 */
export function measureText(text: string, size: TypeSize = 'sm', at?: Element): number {
  const font = fontOf(size, at);
  const key = `${font}\u0000${text}`;
  let w = widths.get(key);
  if (w !== undefined) {
    // the most recent again
    widths.delete(key);
    widths.set(key, w);
    return w;
  }
  w = measured(text, font, size);
  if (widths.size >= MeasureCacheMax) widths.delete(widths.keys().next().value as string);
  widths.set(key, w);
  return w;
}

/** `measureText` without the cache: for strings measured once (a cut's candidates), which would only crowd it. */
export function measureTextOnce(text: string, size: TypeSize = 'sm', at?: Element): number {
  return measured(text, fontOf(size, at), size);
}

/** Forgets the widths kept: a font that came late has the name of the one they were measured with. */
export function forgetWidths(): void {
  widths.clear();
}

/** How many widths are kept now (at most `MeasureCacheMax`). */
export function measuredCount(): number {
  return widths.size;
}

/**
 * Measures with `ctx` (a test's: counting its calls), else headless (`null`), from now; the widths kept are dropped.
 * Returns what puts the context back.
 * @internal
 */
export function useMeasureContext(ctx: Pick<CanvasRenderingContext2D, 'font' | 'measureText'> | null): () => void {
  const before = context;
  context = ctx;
  widths.clear();
  return () => {
    context = before;
    widths.clear();
  };
}
