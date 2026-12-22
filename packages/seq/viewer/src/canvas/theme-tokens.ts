/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import {
  builtInTokens,
  colorHex,
  createTokens,
  type FontStacks,
  type SeqTokenName,
  SeqTokenNames,
  type SeqTokens,
} from '@molstar/seq-core/render';
import { colorHex as rgbHex, rgba32 } from '@molstar/ui/styles/color';
import { readTokenColors, readTokens, resolveColors } from '@molstar/ui/styles/drawing';
import { type ThemeName, themeKindOf, themeOf } from '@molstar/ui/styles/theme';

// The mounted viewer's token table (core _spec "Render", Tokens; viewer _spec "Canvas2D backend", Tokens): the custom
// properties `--msui-*` (`@molstar/ui`'s theme) and `--seq-*` (a host's data colors) of its root, read by
// `@molstar/ui/styles/drawing`, as the core's `SeqTokens`. A token the CSS does not define is the built-in table's, light
// or dark as the root shows; the window's the accent, and a theme the tables do not draw gives the parts of `FromTheme`.

/** The themes the built-in tables are drawn for (`auto` is one of the two). */
const TableThemes: readonly string[] = ['light', 'dark', 'auto'] satisfies ThemeName[];
/**
 * The page's own parts of the drawing in any other theme, each from the theme's nearest token: a well or a ruler tuned
 * for the table's page is wrong on another. Not in the tables' themes: a well is a step fainter than a surface, a
 * ruler than muted text.
 */
const FromTheme: Partial<Record<SeqTokenName, string>> = {
  'seq-track': '--msui-surface',
  'seq-ruler': '--msui-text-muted',
  'seq-grip': '--msui-text-muted',
};

const Fonts = ['--msui-font-sans', '--msui-font-mono'] as const;
/** `--seq-logo-chroma` is a number, not a color. */
const Chroma = '--seq-logo-chroma';
const Colors = [...new Set([...SeqTokenNames.map((n) => `--${n}`), ...Object.values(FromTheme)])];

/** Every custom property the table is read from: what a watch of the theme follows on the elements around the root. */
export const ThemeProperties: readonly string[] = [...Colors, ...Fonts, Chroma];

/** The system colors forced colors name (`CanvasText` and the rest), as hex strings. */
export interface SystemColors {
  readonly Canvas: string;
  readonly CanvasText: string;
  readonly Highlight: string;
  readonly GrayText: string;
}

/** What a browser gives the system colors without a theme to say (its default light scheme), for one that cannot resolve them. */
export const DefaultSystemColors: SystemColors = {
  Canvas: '#ffffff',
  CanvasText: '#000000',
  Highlight: '#3399ff',
  GrayText: '#6d6d6d',
};

/** A color with an opacity (`#rrggbb` with `alpha` in 0..1). */
const withAlpha = (hex: string, alpha: number) =>
  `${hex.slice(0, 7)}${Math.round(alpha * 255)
    .toString(16)
    .padStart(2, '0')}`;

/** How much of the page a wash keeps (the table's `seq-wash`). */
const WashAlpha = 0.2;

/**
 * The tokens under forced colors (viewer _spec "Canvas2D backend", Forced colors): the chrome and the emphasis (the
 * page, ink, lines, accent, selection and hover, the window and its grips, the cell hairline) take the system colors, so
 * the data's ink, the selection and the hover stay visible on whatever the reader's palette is. The data colors stay
 * (the data's meaning is in them), as `forced-color-adjust` leaves a legend's swatches.
 */
export function forcedColorTokens(tokens: SeqTokens, system: SystemColors = DefaultSystemColors): SeqTokens {
  const hex = (name: SeqTokenName) => colorHex(tokens.colors[name]);
  const colors = Object.fromEntries(SeqTokenNames.map((n) => [n, hex(n)])) as Record<SeqTokenName, string>;
  const { Canvas, CanvasText, Highlight, GrayText } = system;
  Object.assign(colors, {
    'msui-bg': Canvas,
    'msui-fg': CanvasText,
    'msui-text': CanvasText,
    'msui-text-muted': GrayText,
    'msui-line': CanvasText,
    'msui-accent': Highlight,
    'msui-accent-muted': withAlpha(Highlight, 0.4),
    'seq-track': Canvas,
    'seq-sequence': CanvasText,
    'seq-missing': GrayText,
    'seq-pending': GrayText,
    'seq-break': CanvasText,
    'seq-hover': Highlight,
    'seq-ruler': CanvasText,
    'seq-window': Highlight,
    'seq-grip': CanvasText,
    'seq-wash': withAlpha(Highlight, 0.2),
    'seq-cell-edge': CanvasText,
  } satisfies Partial<Record<SeqTokenName, string>>);
  return createTokens(tokens.theme, colors, tokens.fonts, tokens.logoChroma);
}

/** The system colors of a root's page. */
export function readSystemColors(root: Element): SystemColors {
  const names = Object.keys(DefaultSystemColors) as (keyof SystemColors)[];
  const read = resolveColors(root, names);
  return Object.fromEntries(
    names.map((n, i) => [n, read[i] ? rgbHex(read[i][0]) : DefaultSystemColors[n]]),
  ) as unknown as SystemColors;
}

/** Whether the platform forces colors now. */
export function forcedColorsActive(win: Window | null | undefined): boolean {
  return !!win?.matchMedia?.('(forced-colors: active)')?.matches;
}

/**
 * The token table of a root, in its theme. Its `theme` is `light` or `dark`, whatever the theme's name: what a spec's
 * `light-dark()` and the color schemes pick by.
 */
export function readThemeTokens(root: Element): SeqTokens {
  const kind = themeKindOf(root);
  const fallback = builtInTokens(kind);
  const read = readTokenColors(root, Colors);
  const parts = TableThemes.includes(themeOf(root)) ? {} : FromTheme;
  const colors = {} as Record<SeqTokenName, string>;
  for (const name of SeqTokenNames) {
    const from = parts[name];
    const c = read[`--${name}`] ?? (from === undefined ? undefined : read[from]);
    colors[name] = colorHex(c ? rgba32(c) : fallback.colors[name]);
  }
  // the window is the accent in every theme, a host's own too
  if (!read['--seq-window']) colors['seq-window'] = colors['msui-accent'];
  // the wash is the page's color, thin
  const page = read['--msui-bg'];
  if (page && !read['--seq-wash']) colors['seq-wash'] = withAlpha(rgbHex(page[0]), WashAlpha);

  const text = readTokens(root, [...Fonts, Chroma]);
  const fonts: FontStacks = {
    sans: text['--msui-font-sans'] || fallback.fonts.sans,
    mono: text['--msui-font-mono'] || fallback.fonts.mono,
  };
  const chroma = Number.parseFloat(text[Chroma]);
  const tokens = createTokens(kind, colors, fonts, chroma >= 0 ? chroma : fallback.logoChroma);
  // under forced colors the system's
  return forcedColorsActive(root.ownerDocument.defaultView)
    ? forcedColorTokens(tokens, readSystemColors(root))
    : tokens;
}
