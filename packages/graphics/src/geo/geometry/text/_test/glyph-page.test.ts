/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { clearFontAtlasCache, type FontAtlas, getFontAtlas, setCanvasModule } from '../font-atlas.js';
import { GlyphPage, GlyphPageSize } from '../glyph-page.js';
import { TextBuilder } from '../text-builder.js';
import { TextBackgroundCoord, TextStride } from '../text.js';

const Size = { ...GlyphPageSize };

/** A canvas whose glyphs are half the font's size wide, each a block that differs by its character */
function createCanvas() {
  let drawn = 0;
  const context = {
    font: '10px sans-serif',
    size: () => Number(/(\d+)px/.exec(context.font)![1]),
    measureText: (text: string) => ({ width: (context.size() / 2) * [...text].length }),
    clearRect() {},
    fillText: (char: string) => (drawn = char.codePointAt(0)! + (context.font.includes('bold') ? 7 : 0)),
    getImageData: (_x: number, _y: number, w: number, h: number) => {
      const data = new Uint8ClampedArray(w * h * 4);
      const s = context.size() / 8;
      for (let y = 2 * s; y < h - 2 * s; ++y) {
        for (let x = s; x < w - s; ++x) data[(y * w + x) * 4 + 3] = (x * 3 + y * drawn) % 11 > 5 ? 255 : 0;
      }
      return { data };
    },
  };
  return { getContext: () => context };
}

beforeEach(() => {
  setCanvasModule({ createCanvas });
  clearFontAtlasCache();
});
afterEach(() => {
  Object.assign(GlyphPageSize, Size);
});
afterAll(() => {
  setCanvasModule(undefined);
  clearFontAtlasCache();
});

/** The bytes of a cell of `atlas` */
function cellBytes(atlas: FontAtlas, char: string) {
  const { x, y, w, h } = atlas.mapped[char];
  const { array, width } = atlas.texture;
  return Array.from({ length: h }, (_, i) => Array.from(array.subarray((y + i) * width + x, (y + i) * width + x + w)));
}

/** Whether no two of the rectangles share a texel, all of them in an image of `width` by `height` */
function expectDisjoint(cells: { x: number; y: number; w: number; h: number }[], width: number, height: number) {
  const taken = new Uint8Array(width * height);
  for (const { x, y, w, h } of cells) {
    expect(x + w <= width && y + h <= height).toBe(true);
    for (let row = y; row < y + h; ++row) {
      const line = taken.subarray(row * width + x, row * width + x + w);
      expect(line.includes(1)).toBe(false);
      line.fill(1);
    }
  }
}

function buildText(str: string, props: Parameters<typeof TextBuilder.create>[0] = {}, chunk = 16) {
  const builder = TextBuilder.create({ fontQuality: 0, ...props }, chunk, chunk);
  builder.add(str, 0, 0, 0, 0, 1, 0);
  return builder.getText();
}
type BuiltText = ReturnType<typeof buildText>;

/** The texture coordinates of the items of `text` (left, top, right, bottom) */
function coords(text: BuiltText) {
  const d = text.textData.ref.value.array;
  return Array.from({ length: text.charCount }, (_, i) =>
    Array.from(d.subarray(i * TextStride + 12, (i + 1) * TextStride)),
  );
}
const rect = ({ x, y, w, h }: { x: number; y: number; w: number; h: number }) => [x, y, x + w, y + h];

describe('GlyphPage', () => {
  it('packs cells of mixed sizes without overlap, each as it was written', () => {
    const page = new GlyphPage({ width: 256, height: 32, maxHeight: 512 });
    const cells: { x: number; y: number; w: number; h: number; value: number }[] = [];
    // the heights of three qualities, widths by a fixed sequence
    for (let i = 0; i < 60; ++i) {
      const h = [12, 24, 31][i % 3];
      const w = 7 + ((i * 13) % 34);
      const at = page.add(new Uint8Array(w * h).fill(i + 1), w, h)!;
      cells.push({ ...at, w, h, value: i + 1 });
    }
    const { array, width, height } = page.texture;
    expect(page.count).toBe(60);
    expect(height).toBeGreaterThan(32);
    expectDisjoint(cells, width, height);
    for (const { x, y, w, h, value } of cells) {
      for (let row = y; row < y + h; ++row) {
        expect(array.subarray(row * width + x, row * width + x + w).every((v) => v === value)).toBe(true);
      }
    }
  });

  it('doubles its rows up to the most, then takes only what a shelf still holds', () => {
    const page = new GlyphPage({ width: 100, height: 16, maxHeight: 40 });
    const image = page.texture;
    const cell = new Uint8Array(1000).fill(1);
    const heights: number[] = [];
    for (let i = 0; i < 4; ++i) {
      expect(page.add(cell, 60, 10)).toEqual({ x: 0, y: i * 10 });
      heights.push(page.texture.height);
    }
    expect(heights).toEqual([16, 32, 32, 40]);
    expect(page.texture).toBe(image);
    expect(image.array.length).toBe(100 * 40);
    expect(page.add(cell, 60, 10)).toBeUndefined();
    expect(page.fits(40, 10)).toBe(true);
    expect(page.fits(40, 9)).toBe(false);
    expect(page.add(cell, 40, 10)).toEqual({ x: 60, y: 30 });
    expect(page.add(cell, 101, 10)).toBeUndefined();
  });
});

describe('fonts on the page of glyphs', () => {
  it('share one image, whatever their font and quality, no cells overlapping', () => {
    const atlases = [
      getFontAtlas({ fontQuality: 0 }),
      getFontAtlas({ fontQuality: 0, fontWeight: 'bold' }),
      getFontAtlas({ fontQuality: 1, fontFamily: 'serif' }),
    ];
    for (const char of 'ABCabc012') for (const atlas of atlases) atlas.get(char);
    const { texture } = atlases[0];
    for (const atlas of atlases) expect(atlas.texture === texture).toBe(true);
    expectDisjoint(
      atlases.flatMap((a) => Object.values(a.mapped)),
      texture.width,
      texture.height,
    );
    // drawn alike beside others as alone, by the one scratch canvas set to each font in turn
    const shared = atlases.map((a) => cellBytes(a, 'b'));
    expect(shared[0]).not.toEqual(shared[1]);
    clearFontAtlasCache();
    for (let i = atlases.length - 1; i >= 0; --i) {
      const alone = getFontAtlas(atlases[i].props);
      alone.get('b');
      expect(cellBytes(alone, 'b')).toEqual(shared[i]);
      clearFontAtlasCache();
    }
  });

  it("keeps the distance field's space around each glyph: its cell ends in it on every side", () => {
    const atlas = getFontAtlas({ fontQuality: 0 });
    atlas.get('A');
    atlas.get('B');
    // the field below the middle (outside a glyph) at the cell's edges, so that filtering mixes in no neighbor's ink
    const rows = cellBytes(atlas, 'B');
    const edge = [...rows[0], ...rows[rows.length - 1], ...rows.map((r) => r[0]), ...rows.map((r) => r[r.length - 1])];
    expect(Math.max(...edge)).toBeLessThan(128);
    expect(Math.max(...rows.flat())).toBeGreaterThan(128);
  });

  it('keeps the texts right when it grows: the same image, coordinates and bytes', () => {
    Object.assign(GlyphPageSize, { width: 512, height: 128, maxHeight: 2048 });
    const text = buildText('AB', { background: true });
    const atlas = getFontAtlas({ fontQuality: 0 });
    const image = atlas.texture;
    const before = { height: image.height, coords: coords(text), bytes: cellBytes(atlas, 'B') };
    // in texels, a background's told apart
    expect(before.coords).toEqual([Array(4).fill(TextBackgroundCoord), rect(atlas.get('A')), rect(atlas.get('B'))]);
    buildText('CDEFGHIJKLMNOPQRST');
    expect(atlas.texture).toBe(image);
    expect(image.height).toBeGreaterThan(before.height);
    expect(text.fontTexture.ref.value).toBe(image);
    expect(coords(text)).toEqual(before.coords);
    expect(rect(atlas.get('B'))).toEqual(before.coords[2]);
    expect(cellBytes(atlas, 'B')).toEqual(before.bytes);
  });
});

describe('a full page of glyphs', () => {
  // cells of 48 by 101 texels at the lowest quality: 5 a shelf, two shelves
  beforeEach(() => void Object.assign(GlyphPageSize, { width: 250, height: 101, maxHeight: 202 }));

  it('is replaced for the text that does not fit, whole on the new one; earlier texts keep the old', () => {
    const warn = vi.spyOn(console, 'warn').mockImplementation(() => {});
    const early = buildText('ABCDEFG');
    const old = getFontAtlas({ fontQuality: 0 });
    const oldCoords = coords(early);
    const oldBytes = old.texture.array.slice();

    // 'A' and 'H' have a place yet, 'J' none; small chunks: an item's elements spread over them
    const props = { background: true, tether: true, attachment: 'top-left' } as const;
    const text = buildText('AHIJK', props, 1);
    const atlas = getFontAtlas({ fontQuality: 0 });
    expect(atlas === old).toBe(false);
    expect(text.fontTexture.ref.value === atlas.texture).toBe(true);
    const all = coords(text);
    expect(all.length).toBe(7);
    expect(all[0]).toEqual(Array(4).fill(TextBackgroundCoord));
    expect(all.slice(2)).toEqual([...'AHIJK'].map((c) => rect(atlas.mapped[c])));
    // all but where the glyphs are is as on a page of their own
    clearFontAtlasCache();
    const alone = buildText('AHIJK', props);
    const n = alone.charCount * TextStride;
    expect(text.textData.ref.value.array.slice(0, n)).toEqual(alone.textData.ref.value.array.slice(0, n));

    expect(early.fontTexture.ref.value === old.texture).toBe(true);
    expect(coords(early)).toEqual(oldCoords);
    // the glyphs of the old page as they were (those that still fitted came after them)
    for (const char of 'ABCDEFG') expect(old.mapped[char]).toBeDefined();
    const g = old.mapped.G;
    expect(old.texture.array.subarray(0, 101 * 250)).toEqual(oldBytes.subarray(0, 101 * 250));
    expect(rect(g)).toEqual(oldCoords[6]);
    // a context keeps the current page's texture alone
    expect(old.texture.kept).toBe(false);
    expect(warn).not.toHaveBeenCalled();
  });

  it('stays for texts whose glyphs it has', () => {
    buildText('ABCDEFGHI');
    const atlas = getFontAtlas({ fontQuality: 0 });
    expect(buildText('IHG').fontTexture.ref.value === atlas.texture).toBe(true);
    expect(getFontAtlas({ fontQuality: 0 })).toBe(atlas);
  });

  it('draws placeholders in a text that alone fills it, warned about once, the same built again', () => {
    const warn = vi.spyOn(console, 'warn').mockImplementation(() => {});
    const str = 'ABCDEFGHIJKLM';
    const text = buildText(str);
    const atlas = getFontAtlas({ fontQuality: 0 });
    // 9 glyphs beside the font's placeholder
    const placeholder = rect(atlas.placeholder);
    expect(coords(text)).toEqual([...str].map((c, i) => (i < 9 ? rect(atlas.mapped[c]) : placeholder)));
    const again = buildText(str);
    expect(again.fontTexture.ref.value === atlas.texture).toBe(true);
    expect(coords(again)).toEqual(coords(text));
    expect(warn).toHaveBeenCalledTimes(1);
  });

  it('is replaced where a new font has no place for its first glyph', () => {
    buildText('ABCDEFGHI');
    const old = getFontAtlas({ fontQuality: 0 });
    const text = buildText('A', { fontWeight: 'bold' });
    const bold = getFontAtlas({ fontQuality: 0, fontWeight: 'bold' });
    expect(bold.texture === old.texture).toBe(false);
    expect(coords(text)).toEqual([rect(bold.mapped.A)]);
    expect(bold.placeholder.w).toBeGreaterThan(0);
  });
});
