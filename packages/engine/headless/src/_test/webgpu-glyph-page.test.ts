/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { clearFontAtlasCache, getFontAtlas, setCanvasModule } from '@molstar/graphics/geo/geometry/text/font-atlas';
import { GlyphPageSize } from '@molstar/graphics/geo/geometry/text/glyph-page';
import { Text } from '@molstar/graphics/geo/geometry/text/text';
import { TextBuilder } from '@molstar/graphics/geo/geometry/text/text-builder';
import * as Shape from '@molstar/graphics/geo/shape/shape';
import { ShapeRepresentation } from '@molstar/graphics/repr/shape/representation';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

// @module-tag medium

const Size = 128;

// glyphs drawn as bars, how many by the character, thicker in bold (Node has no canvas)
beforeAll(() => {
  let char = 0;
  const context = {
    font: '',
    size: () => Number(/(\d+)px/.exec(context.font)![1]),
    measureText: (text: string) => ({ width: context.size() * 0.75 * text.length }),
    clearRect() {},
    fillText: (text: string) => (char = text.charCodeAt(0) % 4),
    getImageData: (_x: number, _y: number, w: number, h: number) => {
      const data = new Uint8ClampedArray(w * h * 4);
      const s = context.size() / 16;
      const thick = context.font.includes('bold') ? 2 * s : s;
      for (let bar = 0; bar <= char; ++bar) {
        const left = Math.round((3 + bar * 3) * s);
        for (let y = Math.round(h * 0.3); y < h * 0.7; ++y) {
          for (let x = left; x < left + thick; ++x) data[(y * w + x) * 4 + 3] = 255;
        }
      }
      return { data };
    },
  };
  setCanvasModule({ createCanvas: () => ({ getContext: () => context }) });
});
const PageSize = { ...GlyphPageSize };
afterEach(() => {
  Object.assign(GlyphPageSize, PageSize);
  clearFontAtlasCache();
});
afterAll(() => setCanvasModule(undefined));

type Props = Partial<PD.Values<Text.Params>>;

/** The images of `scene`'s steps, each after its labels were built and added */
async function withLabels(
  f: (
    add: (str: string, y: number, props?: Props) => Promise<Text>,
    image: () => Promise<Uint8ClampedArray>,
  ) => Promise<void>,
) {
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
  try {
    await plugin.init();
    const canvas = plugin.canvas3d!;
    canvas.setProps({ cameraFog: { name: 'off', params: {} } });
    let time = 0;
    await f(
      async (str, y, props = {}) => {
        const p = { ...PD.getDefaultValues(Text.Params), sizeFactor: 15, ...props };
        const builder = TextBuilder.create(p, 1, 1);
        builder.add(str, 0, y, 0, 0, 1, 0);
        const text = builder.getText();
        const repr = ShapeRepresentation(
          () =>
            Shape.create(
              'label',
              {},
              text,
              () => Color(0x2040ff),
              () => 1,
              () => 'label',
            ),
          Text.Utils,
        );
        await repr.createOrUpdate(p, {}).run();
        canvas.add(repr);
        canvas.commit(true);
        return text;
      },
      async () => {
        // the pipelines compile in the background
        for (let i = 0; i < 3; ++i) {
          canvas.requestDraw();
          canvas.tick((time += 1000) as never, { isSynchronous: true });
          await canvas.graphics.resources.pending.whenReady();
        }
        const { data } = await plugin.getImageRaw({ width: Size, height: Size });
        expect(canvas.graphics.takeErrors?.() ?? []).toEqual([]);
        return data;
      },
    );
  } finally {
    plugin.dispose();
  }
}

/** Labels at the edges of the view: the scene's bounds, which the camera fits, are theirs whatever else is added */
async function addAtEdges(add: (str: string, y: number, props?: Props) => Promise<Text>, str: string, props?: Props) {
  for (const y of [40, -40]) await add(str, y, props);
}

function differing(a: Uint8ClampedArray, b: Uint8ClampedArray, tolerance = 0) {
  let count = 0;
  for (let i = 0; i < a.length; ++i) if (Math.abs(a[i] - b[i]) > tolerance) count += 1;
  return count;
}
/** the image's rows from `start` to `end` */
const rows = (data: Uint8ClampedArray, start: number, end: number) => data.subarray(start * Size * 4, end * Size * 4);
/** pixels by a predicate of their color */
function pixels(data: Uint8ClampedArray, is: (r: number, g: number, b: number) => boolean) {
  let count = 0;
  for (let i = 0; i < data.length; i += 4) if (is(data[i], data[i + 1], data[i + 2])) count += 1;
  return count;
}

describe.skipIf(!WebGPU.module)('labels on the page of glyphs on WebGPU', () => {
  it('look the same after the page grew under them, two fonts, a background and an outline in one frame', async () => {
    GlyphPageSize.height = 512;
    await withLabels(async (add, image) => {
      const text = await add('ABC', 10, { background: true, backgroundColor: Color(0xff0000), backgroundOpacity: 1 });
      await add('AC', -10, { fontWeight: 'bold', borderWidth: 0.2, borderColor: Color(0x00aa00) });
      await addAtEdges(add, 'DEFGHIJKL');
      const before = await image();
      expect(pixels(before, (r, g, b) => r > 200 && g < 60 && b < 60)).toBeGreaterThan(100);
      expect(pixels(before, (r, g, b) => b > 150 && r < 90)).toBeGreaterThan(20);
      expect(pixels(before, (r, g, b) => g > r + 40 && g > b + 20)).toBeGreaterThan(5);

      const page = text.fontTexture.ref.value;
      const { height } = page;
      // the same labels at another quality: their glyphs grow the page
      await addAtEdges(add, 'DEFGHIJKL', { fontQuality: 4 });
      expect(page.height).toBeGreaterThan(height);
      const after = await image();
      expect(differing(rows(before, 44, 84), rows(after, 44, 84))).toBe(0);
    });
  }, 60_000);

  it('look the same wherever their cells are, and on a page of their own beside the old one', async () => {
    const images: Uint8ClampedArray[] = [];
    const draw = () =>
      withLabels(async (add, image) => {
        await add('ABC', 0, { background: true });
        await addAtEdges(add, 'A');
        images.push(await image());
      });
    await draw();
    clearFontAtlasCache();
    // other fonts' glyphs first
    for (const c of 'ABCDEFGHIJKLMNOPQRSTUV') getFontAtlas({ fontQuality: 2, fontFamily: 'serif' }).get(c);
    const { x, y } = getFontAtlas({}).get('Z');
    expect(x + y).toBeGreaterThan(0);
    await draw();
    // coordinates of another row and column: the same to the rounding of the filter
    expect(differing(images[0], images[1], 2)).toBe(0);
  }, 60_000);

  it('keep their glyphs when the page is replaced for a text that does not fit', async () => {
    Object.assign(GlyphPageSize, { width: 1024, height: 405, maxHeight: 405 });
    await withLabels(async (add, image) => {
      const first = await add('A', 12);
      await addAtEdges(add, 'AAA');
      const before = await image();
      const second = await add('BCD', -12);
      expect(second.fontTexture.ref.value === first.fontTexture.ref.value).toBe(false);
      const after = await image();
      // the upper half as it was, the lower one with the new label
      const half = Size / 2;
      expect(differing(rows(before, 0, half), rows(after, 0, half))).toBe(0);
      expect(differing(rows(before, half, Size), rows(after, half, Size))).toBeGreaterThan(100);
    });
  }, 60_000);
});
