/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { parseCssColor } from '../styles/color.js';

// The ink of a canvas (stage §2): what is drawn over a canvas (a toolbar, a label, a band) takes its theme from the
// canvas's background color, not from the UI's theme, so it stays readable on whatever the app draws. Generic: a CSS
// color in, a theme out. DOM-free (a color it cannot read is the view's to resolve, `CanvasInk.resolved`).

/**
 * The theme of the chrome over a canvas: `dark` chrome (light text) on a dark background, `light` on a light one;
 * `contrast` on a dark one while the UI around it is in high contrast (`inkIn`).
 */
export type InkTheme = 'light' | 'dark' | 'contrast';

/** What a control drawn over a canvas needs: the canvas's color (a CSS color) and the chrome's theme on it. */
export interface CanvasInk {
  readonly theme: InkTheme;
  /** The app's color as given (the stage's background). */
  readonly color: string;
  /**
   * Whether `theme` was read from the color. False for a color this module does not parse (`oklch()`, `var()`) or one
   * not opaque (alpha below 1: what is behind it shows through): `theme` is then `light`, and a view resolves it
   * through the CSS engine (stage §2).
   */
  readonly resolved: boolean;
}

/** The relative luminance (WCAG 2, 0..1) of a `0xRRGGBB` color. */
export function luminance(color: number): number {
  return (
    0.2126 * channel((color >> 16) & 0xff) + 0.7152 * channel((color >> 8) & 0xff) + 0.0722 * channel(color & 0xff)
  );
}

function channel(c: number): number {
  const v = c / 255;
  return v <= 0.04045 ? v / 12.92 : ((v + 0.055) / 1.055) ** 2.4;
}

/** Where black and white text have the same contrast against a background (WCAG: (L + 0.05)² = 1.05 × 0.05). */
export const InkThreshold = 0.179;

export function themeForLuminance(l: number): InkTheme {
  return l < InkThreshold ? 'dark' : 'light';
}

export function themeForColor(color: number): InkTheme {
  return themeForLuminance(luminance(color));
}

/**
 * The ink in a UI of theme `ui` (styles §1): dark chrome is the `contrast` theme's while the UI is in it (dark too, with
 * the accent, the text and the edges the person asked for). On a light canvas it stays `light`: the contrast theme's
 * colors are for a dark one.
 */
export function inkIn(ink: InkTheme, ui: string | undefined): InkTheme {
  return ink === 'dark' && ui === 'contrast' ? 'contrast' : ink;
}

/**
 * The ink on a background color (a CSS color, kept as given), in a UI of theme `ui` (`inkIn`). A color that does not
 * parse, or one not opaque (what is behind it shows through: a nearly transparent black is the page's color, not black),
 * is not resolved: light chrome until a view composites it over what is behind it through the CSS engine (stage §2).
 */
export function inkForColor(color: string, ui?: string): CanvasInk {
  const parsed = parseCssColor(color);
  return parsed === undefined || parsed[1] < 1
    ? { theme: 'light', color, resolved: false }
    : { theme: inkIn(themeForColor(parsed[0]), ui), color, resolved: true };
}
