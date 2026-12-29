/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Adam Midlik <midlik@gmail.com>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { edt } from '@molstar/core/math/geometry/distance-transform';
import type { TextureImage } from '@molstar/graphics/gl/renderable/util';
import { RUNNING_IN_NODEJS } from '@molstar/core/util/nodejs-shims';
import { TextMeasure } from '@molstar/core/util/text-measure';
import { GlyphPage } from './glyph-page.js';

/**
 * The page the glyphs of every font are drawn into, and the fonts drawn in it, by their CSS string (light: metrics and
 * where the page holds each grapheme; a page holds a cell of each at least, so their number is bounded with it). A full
 * page is replaced (`turnGlyphPage`), its fonts with it; the texts built from it keep it (`_spec/text.md` §3.1).
 */
let _page: GlyphPage | undefined;
const FontAtlases = new Map<string, FontAtlas>();

function getCurrentPage() {
  return (_page ??= new GlyphPage());
}

function dropPage() {
  _page?.retire();
  _page = undefined;
  FontAtlases.clear();
}

/**
 * Replaces the page of glyphs, which has no place for a text's, by a new one, and gives the atlas for `props` on it.
 * Texts built from the full page keep it, those begun from now on draw into the new one.
 */
export function turnGlyphPage(props: Partial<FontAtlasProps>) {
  dropPage();
  return getFontAtlas(props);
}

/** Only the props the atlas depends on, whatever else `props` carries (all of Text's params, say). */
function fontAtlasProps(props: Partial<FontAtlasProps>): FontAtlasProps {
  const d = FontAtlasDefaults;
  return {
    fontFamily: props.fontFamily ?? d.fontFamily,
    fontQuality: props.fontQuality ?? d.fontQuality,
    fontStyle: props.fontStyle ?? d.fontStyle,
    fontVariant: props.fontVariant ?? d.fontVariant,
    fontWeight: props.fontWeight ?? d.fontWeight,
  };
}

function fontAtlasFontSize(fontQuality: number) {
  return 64 * (fontQuality + 1);
}

/** The CSS font the atlas for `props` draws its glyphs with (`ctx.font`), at the atlas's size. */
export function getFontAtlasFont(props: Partial<FontAtlasProps>) {
  const p = fontAtlasProps(props);
  const fonts = FontFamilyFonts[p.fontFamily] ?? p.fontFamily;
  return `${p.fontStyle} ${p.fontVariant} ${p.fontWeight} ${fontAtlasFontSize(p.fontQuality)}px ${fonts}`;
}

export function getFontAtlas(props: Partial<FontAtlasProps>) {
  const p = fontAtlasProps(props);
  const key = getFontAtlasFont(p);
  let atlas = FontAtlases.get(key);
  if (!atlas) {
    atlas = new FontAtlas(p);
    FontAtlases.set(key, atlas);
    // drawn with fallback glyphs while a web font loads: dropped when it arrives (`loadFont`)
    loadFont(key);
  }
  return atlas;
}

/**
 * The fonts each generic family draws with: a CSS font-family list, tried in order, the generic family last (the UI's
 * theme stacks for sans-serif and monospace; labels.md §2). An entry
 * may name a web font (CSS `@font-face`, a Google Fonts stylesheet, a `FontFace` added to `document.fonts`): it is
 * downloaded only when an atlas needs it (`loadFontAtlasFonts`). Change entries with `setFontFamilyFonts`.
 */
export const FontFamilyFonts: { readonly [F in FontFamily]: string } = {
  'sans-serif': '"Helvetica Neue", "Segoe UI", Helvetica, "Source Sans Pro", Arial, sans-serif',
  monospace: 'ui-monospace, "SF Mono", Menlo, Consolas, "Liberation Mono", monospace',
  serif: 'Georgia, Cambria, "Times New Roman", "Liberation Serif", serif',
  cursive: 'cursive',
};

/**
 * Sets the fonts `family` draws with (a CSS font-family list, e.g. `'Inter, sans-serif'`). Texts built from then on use
 * them; existing texts keep their glyphs until rebuilt, so set the table before the first labels are drawn.
 */
export function setFontFamilyFonts(family: FontFamily, fonts: string) {
  (FontFamilyFonts as { [F in FontFamily]: string })[family] = fonts;
}

/**
 * How long text visuals wait for a web font; past it they draw a fallback, which stays until they rebuild after the font
 * arrived (labels.md §3).
 */
const FontLoadTimeoutMs = 3000;
/** What waiting on a font in flight resolves with: its arrival, or the timeout. */
const FontLoads = new Map<string, Promise<void>>();
/** Fonts whose download failed (or that loaded and still do not match): the fallback stays, nothing to wait for. */
const FailedFonts = new Set<string>();

function isFontLoaded(fontFaces: FontFaceSet, font: string) {
  try {
    return fontFaces.check(font);
  } catch {
    return true; // not a valid CSS font: nothing to load (the atlas draws the generic family)
  }
}

/** A promise while any font of `font` (a CSS font) is a web font not loaded yet; undefined in Node and once loaded or failed (labels.md §3). */
function loadFont(font: string): Promise<void> | undefined {
  const fontFaces = typeof document !== 'undefined' ? document.fonts : undefined;
  if (!fontFaces || FailedFonts.has(font)) return;
  const pending = FontLoads.get(font);
  if (pending) return pending;
  if (isFontLoaded(fontFaces, font)) return;

  // runs as the reaction that settles `arrived`, before anything awaiting it: a visual that waited builds with the
  // font. Any atlas cached for it was drawn before it arrived: while it was in flight, or before the page knew the
  // face at all (`check` is true for a family with no face yet), so it is dropped.
  const settle = () => {
    FontLoads.delete(font);
    clearTimeout(timer);
    if (!isFontLoaded(fontFaces, font)) {
      FailedFonts.add(font);
      return;
    }
    // its glyphs are drawn again into the page, the fallback's cells unused until the page is replaced
    FontAtlases.delete(font);
    dropScratchFont();
  };
  let timer: ReturnType<typeof setTimeout> | undefined;
  const arrived = fontFaces.load(font).then(settle, settle);
  const waited = Promise.race([
    arrived,
    new Promise<void>((resolve) => (timer = setTimeout(resolve, FontLoadTimeoutMs))),
  ]);
  FontLoads.set(font, waited);
  return waited;
}

/**
 * Downloads the web fonts the atlas for `props` draws with, if any is not loaded yet; undefined when there is nothing
 * to wait for (system fonts, loaded fonts, Node). Await it before building texts so they get the font, not a fallback.
 */
export function loadFontAtlasFonts(props: Partial<FontAtlasProps>): Promise<void> | undefined {
  return loadFont(getFontAtlasFont(props));
}

/**
 * `build()`, after the fonts of the atlas for `props` are loaded (`loadFontAtlasFonts`), or failed, or 3 s passed;
 * synchronous when there is nothing to wait for.
 */
export function withFontAtlasFonts<T>(props: Partial<FontAtlasProps>, build: () => T): T | Promise<T> {
  const loading = loadFontAtlasFonts(props);
  return loading ? loading.then(build) : build();
}

/**
 * Drops every cached atlas, their page of glyphs and what is known about web fonts (in flight, failed): texts built
 * from then on draw into a new page. For tests, which restore the module state they change, and for an app that changed
 * its fonts.
 */
export function clearFontAtlasCache() {
  dropPage();
  _scratch = undefined;
  FontLoads.clear();
  FailedFonts.clear();
}

export type FontFamily = 'sans-serif' | 'monospace' | 'serif' | 'cursive';
const GenericFamilies = new Set<string>(['sans-serif', 'monospace', 'serif', 'cursive']);
export type FontStyle = 'normal' | 'italic' | 'oblique';
export type FontVariant = 'normal' | 'small-caps';
export type FontWeight = 'normal' | 'bold';

export const FontAtlasParams = {
  fontFamily: PD.Select('sans-serif', [
    ['sans-serif', 'Sans Serif'],
    ['monospace', 'Monospace'],
    ['serif', 'Serif'],
    ['cursive', 'Cursive'],
  ] as [FontFamily, string][]),
  fontQuality: PD.Select(3, [
    [0, 'lower'],
    [1, 'low'],
    [2, 'medium'],
    [3, 'high'],
    [4, 'higher'],
  ]),
  fontStyle: PD.Select('normal', [
    ['normal', 'Normal'],
    ['italic', 'Italic'],
    ['oblique', 'Oblique'],
  ] as [FontStyle, string][]),
  fontVariant: PD.Select('normal', [
    ['normal', 'Normal'],
    ['small-caps', 'Small Caps'],
  ] as [FontVariant, string][]),
  fontWeight: PD.Select('normal', [
    ['normal', 'Normal'],
    ['bold', 'Bold'],
  ] as [FontWeight, string][]),
};
export type FontAtlasParams = typeof FontAtlasParams;
export type FontAtlasProps = PD.Values<FontAtlasParams>;
const FontAtlasDefaults = PD.getDefaultValues(FontAtlasParams);

export type FontAtlasMap = {
  x: number;
  y: number;
  w: number;
  h: number;
  nw: number;
  nh: number; // normalized to lineheight
  /** Where the pen starts in the cell, from its left edge, normalized to lineheight: ink left of the pen fits. */
  left: number;
};

/**
 * A font's glyphs: its metrics, the measure of its text and where the page of glyphs (`GlyphPage`, one for every font)
 * holds each grapheme. It stays with its page: once another took over, `getFontAtlas` gives a new one.
 */
export class FontAtlas {
  readonly props: Readonly<FontAtlasProps>;
  readonly mapped: { [k: string]: FontAtlasMap } = {};
  readonly placeholder: FontAtlasMap;

  private readonly cutoff = 0.5;
  readonly buffer: number;
  private readonly radius: number;

  readonly lineHeight: number;
  /** The font's size (px) the glyphs are drawn at: a label `lineHeight / fontSize` its font size tall */
  readonly fontSize: number;

  /** The CSS font the glyphs are drawn with */
  private font: string;
  /** The widest glyph cell: an em dash, a wide emoji, with the buffer on both sides. */
  private readonly maxWidth: number;
  private readonly middle: number;
  /** Widths of text in this font, normalized to lineheight (`layout`). */
  private readonly measure: TextMeasure;

  /** The image of the page, which holds the glyphs of other fonts too (cells of `mapped` in its texels) */
  get texture(): TextureImage<Uint8Array> {
    return this.page.texture;
  }

  constructor(
    props: Partial<FontAtlasProps> = {},
    readonly page: GlyphPage = getCurrentPage(),
  ) {
    const p = fontAtlasProps(props);
    this.props = p;

    // create measurements
    const fontSize = fontAtlasFontSize(p.fontQuality);
    this.fontSize = fontSize;
    this.buffer = fontSize / 8;
    this.radius = fontSize / 3;
    this.lineHeight = Math.round(fontSize + 2 * this.buffer + this.radius);
    this.maxWidth = Math.round(this.lineHeight * 1.5);
    this.middle = Math.ceil(this.lineHeight / 2);

    this.font = getFontAtlasFont(p);
    // a canvas keeps the font it has where it cannot parse one: tell by its size
    getScratch(this.maxWidth, this.lineHeight).context.font = '10px sans-serif';
    dropScratchFont();
    if (!String(this.useScratch().context.font).includes(`${fontSize}px`)) {
      // not a valid CSS font: draw the generic family instead
      const generic = GenericFamilies.has(p.fontFamily) ? p.fontFamily : 'sans-serif';
      console.warn(`Font atlas: invalid CSS font '${this.font}', drawing ${generic}`);
      this.font = `${p.fontStyle} ${p.fontVariant} ${p.fontWeight} ${fontSize}px ${generic}`;
    }
    this.measure = new TextMeasure((text) => this.useScratch().context.measureText(text).width / this.lineHeight);

    // replacement Character: none of its own only where the page is full, its cell then empty
    this.placeholder = { x: 0, y: 0, w: 0, h: 0, nw: 0, nh: 0, left: 0 };
    this.placeholder = this.find(String.fromCharCode(0xfffd)) ?? this.placeholder;
  }

  /** The cell of `char`, drawn into the page if new; the placeholder's where the page has no place for it */
  get(char: string): FontAtlasMap {
    const cell = this.find(char);
    if (cell) return cell;
    if (!this.page.isFull) console.warn('Font atlas: the page of glyphs is full, drawing placeholders');
    this.page.isFull = true;
    // kept, so that the texts of this page built again do not try again
    return (this.mapped[char] = this.placeholder);
  }

  /** As `get`, but undefined where the page has no place for a new glyph */
  find(char: string): FontAtlasMap | undefined {
    const mapped = this.mapped[char];
    if (mapped !== undefined) return mapped;

    const cell = this.measureCell(char);
    const { w, h, left } = cell;
    if (!this.page.fits(w, h)) return;
    this.draw(char, cell);
    const { x, y } = this.page.add(this.useScratch().data, w, h)!;
    return (this.mapped[char] = {
      x,
      y,
      w,
      h,
      nw: w / this.lineHeight,
      nh: h / this.lineHeight,
      left: left / this.lineHeight,
    });
  }

  /**
   * The graphemes of `text` and where each glyph's pen starts, normalized to lineheight: advances measured in this
   * font with the kerning of each pair (`TextMeasure`). Place a glyph's cell `get(grapheme).left` before its pen.
   */
  layout(text: string) {
    return this.measure.layout(text);
  }

  /** The size of the cell of `char` and where its pen starts in it, in texels */
  private measureCell(char: string) {
    // the cell holds the ink, which may reach left of the pen or right of the advance ('j', 'f', italics), and the
    // buffer for the distance field on both sides
    const m = this.useScratch().context.measureText(char);
    const inkLeft = Math.max(0, Math.ceil(m.actualBoundingBoxLeft ?? 0));
    const inkRight = Math.max(m.width, m.actualBoundingBoxRight ?? 0);
    const w = Math.min(this.maxWidth, Math.ceil(inkLeft + inkRight + 2 * this.buffer));
    return { w, h: this.lineHeight, left: this.buffer + inkLeft };
  }

  /** Draws the distance field of `char` into the scratch data, its cell row by row */
  draw(char: string, { w, h, left } = this.measureCell(char)) {
    const { context: ctx, data, gridOuter, gridInner, f, d: dist, v, z } = this.useScratch();
    const n = w * h;

    ctx.clearRect(0, 0, w, h); // clear scratch area
    ctx.fillText(char, left, this.middle); // draw text
    const imageData = ctx.getImageData(0, 0, w, h);

    for (let i = 0; i < n; i++) {
      const a = imageData.data[i * 4 + 3] / 255; // alpha value
      gridOuter[i] = a === 1 ? 0 : a === 0 ? Number.MAX_SAFE_INTEGER : Math.pow(Math.max(0, 0.5 - a), 2);
      gridInner[i] = a === 1 ? Number.MAX_SAFE_INTEGER : a === 0 ? 0 : Math.pow(Math.max(0, a - 0.5), 2);
    }

    edt(gridOuter, w, h, f, dist, v, z);
    edt(gridInner, w, h, f, dist, v, z);

    for (let i = 0; i < n; i++) {
      const d = gridOuter[i] - gridInner[i];
      data[i] = Math.max(0, Math.min(255, Math.round(255 - 255 * (d / this.radius + this.cutoff))));
    }
  }

  /** The scratch canvas and arrays, of a size for this font's cells, the canvas set to its font */
  private useScratch() {
    const scratch = getScratch(this.maxWidth, this.lineHeight);
    if (scratch.font !== this.font) {
      scratch.font = this.font;
      scratch.context.font = this.font;
    }
    return scratch;
  }
}

/** What glyphs are drawn and measured with, shared by the fonts: one canvas and the arrays of the distance transform */
type Scratch = {
  readonly width: number;
  readonly height: number;
  readonly context: CanvasRenderingContext2D;
  /** The font the canvas was set to */
  font: string | undefined;
  readonly data: Uint8Array;
  readonly gridOuter: Float64Array;
  readonly gridInner: Float64Array;
  readonly f: Float64Array;
  readonly d: Float64Array;
  readonly z: Float64Array;
  readonly v: Int16Array;
};
let _scratch: Scratch | undefined;

/** The scratch for cells of up to `width` by `height`, made again where the one there is smaller */
function getScratch(width: number, height: number): Scratch {
  if (_scratch && _scratch.width >= width && _scratch.height >= height) return _scratch;
  width = Math.max(width, _scratch?.width ?? 0);
  height = Math.max(height, _scratch?.height ?? 0);
  const context = createCanvasContext(width, height, { willReadFrequently: true })!;
  context.fillStyle = 'black';
  context.textBaseline = 'middle';
  // kerning on where the canvas has the setting (not node-canvas, which kerns by default)
  if ('fontKerning' in context) context.fontKerning = 'normal';
  const size = width * height;
  const side = Math.max(width, height);
  _scratch = {
    width,
    height,
    context,
    font: undefined,
    data: new Uint8Array(size),
    gridOuter: new Float64Array(size),
    gridInner: new Float64Array(size),
    f: new Float64Array(side),
    d: new Float64Array(side),
    z: new Float64Array(side + 1),
    v: new Int16Array(side),
  };
  return _scratch;
}

/** The canvas is set to a font before its next use, whichever it has */
function dropScratchFont() {
  if (_scratch) _scratch.font = undefined;
}

/** Type of imported `canvas` module (not using `typeof import('canvas')` to avoid missing types) */
type CanvasModule = any;
let _canvas: CanvasModule | undefined;
function getCanvasModule(): CanvasModule {
  if (!_canvas)
    throw new Error(
      "When running in Node.js and wanting to use Canvas API, call mol-util/data-source's setCanvasModule function first and pass imported `canvas` module to it.",
    );
  return _canvas;
}
/** Set `canvas` module, before using Canvas API functionality in NodeJS. Usage: `setCanvasModule(require('canvas')); // some code `*/
export function setCanvasModule(canvas: CanvasModule) {
  // the next glyph is drawn with the new module (without one, what there is stays usable)
  if (canvas && canvas !== _canvas) _scratch = undefined;
  _canvas = canvas;
}
/** Return a newly created canvas context (using a canvas HTML element in browser, canvas module in NodeJS) */
function createCanvasContext(
  width: number,
  height: number,
  options?: CanvasRenderingContext2DSettings,
): CanvasRenderingContext2D | null {
  if (RUNNING_IN_NODEJS) {
    const canvas = getCanvasModule().createCanvas(width, height);
    return canvas.getContext('2d', options) as unknown as CanvasRenderingContext2D;
  } else {
    const canvas = document.createElement('canvas');
    canvas.width = width;
    canvas.height = height;
    return canvas.getContext('2d', options);
  }
}
