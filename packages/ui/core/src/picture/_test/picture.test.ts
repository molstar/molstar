/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import {
  type CropBox,
  CropHandles,
  clampCrop,
  cropMin,
  cropPixels,
  croppedTo,
  cropStyle,
  dragCrop,
  drawCrop,
  growCrop,
  sameCrop,
  WholeBox,
} from '../crop-box.js';
import { PictureFormats, pictureFormat } from '../format.js';
import {
  CanvasMaxSide,
  lengthPixels,
  mostDpi,
  NamedSizes,
  printPixels,
  printIn,
  shownPrint,
  sizeProblem,
} from '../size.js';

const close = (a: object, b: Record<string, number>) => {
  for (const [k, v] of Object.entries(b)) expect((a as Record<string, number>)[k], k).toBeCloseTo(v, 10);
};

describe('a picture’s size (picture §1)', () => {
  it('sizes by name, each once', () => {
    expect(NamedSizes.map((s) => `${s.id} ${s.label} ${s.width}×${s.height}`)).toEqual([
      'hd HD 1280×720',
      'full-hd Full HD 1920×1080',
      'uhd 4K 3840×2160',
      '8k 8K 7680×4320',
    ]);
  });

  it('a print size: its pixels at its dots an inch, the same paper in the other unit, rounded only where shown', () => {
    const a = { width: 180, height: 120, unit: 'mm', dpi: 300 } as const;
    expect(printPixels(a)).toEqual({ width: 2126, height: 1417 });
    const b = printIn(a, 'in');
    expect(b.unit).toBe('in');
    expect(b.width).toBeCloseTo(180 / 25.4, 12);
    expect(printPixels(b)).toEqual({ width: 2126, height: 1417 });
    expect(shownPrint(b)).toEqual({ width: 7.09, height: 4.72, unit: 'in', dpi: 300 });
    expect(shownPrint({ ...a, width: 180.04 }).width).toBe(180);
    expect(printIn(a, 'mm')).toBe(a);
    expect(lengthPixels(20, 'mm', 254)).toBe(200);
  });

  it('inches are pixels by one multiplication, no trip through mm: every hundredth of one, at the dots in use', () => {
    for (const dpi of [72, 75, 96, 100, 150, 300, 600])
      for (let n = 100; n <= 2000; n++) {
        const side = n / 100;
        const { width } = printPixels({ width: side, height: 1, unit: 'in', dpi });
        if (width !== Math.round(side * dpi)) expect(width, `${side} in at ${dpi}`).toBe(Math.round(side * dpi));
      }
    expect(printPixels({ width: 1.5, height: 1, unit: 'in', dpi: 75 }).width).toBe(113);
  });

  it('what is wrong with a size: the smallest side is the caller’s; the largest and the pixels only where given', () => {
    const size = (width: number, height: number) => ({ width, height });
    expect(sizeProblem(size(100, 100), { minSide: 16 })).toBeUndefined();
    expect(sizeProblem(size(100, 15), { minSide: 16 })).toBe('small');
    expect(sizeProblem(size(Number.NaN, 100), { minSide: 16 })).toBe('small');
    expect(sizeProblem(size(CanvasMaxSide + 1, 100), { minSide: 16 })).toBeUndefined();
    expect(sizeProblem(size(CanvasMaxSide + 1, 100), { minSide: 16, maxSide: CanvasMaxSide })).toBe('large');
    expect(sizeProblem(size(1000, 1001), { minSide: 16, maxPixels: 1e6 })).toBe('many');
  });

  it('the most dots an inch a print can have: within the bounds, one more is past them', () => {
    const print = { width: 1000, height: 1000, unit: 'mm', dpi: 600 } as const;
    for (const bounds of [
      { minSide: 1, maxPixels: 16384 * 16384 },
      { minSide: 1, maxSide: 16383 },
      { minSide: 1, maxSide: 10_000, maxPixels: 5e7 },
    ]) {
      const dpi = mostDpi(print, bounds);
      expect(sizeProblem(printPixels({ ...print, dpi }), bounds)).toBeUndefined();
      expect(sizeProblem(printPixels({ ...print, dpi: dpi + 1 }), bounds)).toBeDefined();
    }
    expect(mostDpi(print, { minSide: 1 })).toBe(600);
    // inches as inches
    expect(mostDpi({ width: 10, height: 10, unit: 'in', dpi: 600 }, { minSide: 1, maxSide: 1000 })).toBe(100);
  });
});

describe('a picture’s format (picture §2)', () => {
  it('what each can hold, its file and its type', () => {
    expect(PictureFormats.filter((f) => f.transparency).map((f) => f.id)).toEqual(['png', 'webp']);
    expect(PictureFormats.filter((f) => f.lossy).map((f) => f.id)).toEqual(['jpeg', 'jpeg-hdr', 'webp']);
    expect(PictureFormats.filter((f) => f.hdr).map((f) => f.id)).toEqual(['jpeg-hdr']);
    expect(pictureFormat('jpeg-hdr')).toMatchObject({ type: 'image/jpeg', extension: 'jpg' });
    expect(pictureFormat('webp').maxSide).toBe(2 ** 14 - 1);
  });
});

describe('a crop (picture §3)', () => {
  const min = { x: 0.1, y: 0.1 };
  const box = { x: 0.2, y: 0.2, width: 0.5, height: 0.5 };

  it('stays inside the picture, at least its smallest side', () => {
    expect(clampCrop({ x: 0.9, y: -1, width: 0.5, height: 2 })).toEqual({ x: 0.5, y: 0, width: 0.5, height: 1 });
    expect(clampCrop({ x: 0.5, y: 0.5, width: 0, height: 0 }, min)).toEqual({
      x: 0.5,
      y: 0.5,
      width: 0.1,
      height: 0.1,
    });
    expect(cropMin(32, { width: 64, height: 16 })).toEqual({ x: 0.5, y: 1 });
  });

  it('dragged: an edge or a corner moves, the opposite ones stay; kept inside the picture and ≥ the minimum', () => {
    // the other axis exactly as it was
    close(dragCrop(box, 'e', 0.1, 0.3, min), { x: 0.2, y: 0.2, width: 0.6, height: 0.5 });
    expect(dragCrop(box, 'e', 0.1, 0.3, min).height).toBe(0.5);
    const nw = dragCrop(box, 'nw', -0.1, 0.1, min);
    close(nw, { x: 0.1, y: 0.3 });
    expect(nw.x + nw.width).toBeCloseTo(0.7, 10);
    expect(nw.y + nw.height).toBeCloseTo(0.7, 10);
    // past the picture: stops at it; past the opposite edge: stops at the minimum
    close(dragCrop(box, 'se', 5, 5, min), { x: 0.2, y: 0.2, width: 0.8, height: 0.8 });
    const tiny = dragCrop(box, 'w', 5, 0, min);
    expect(tiny.width).toBeCloseTo(0.1, 10);
    expect(tiny.x + tiny.width).toBeCloseTo(0.7, 10);
    close(dragCrop(box, 'move', 1, -1, min), { x: 0.5, y: 0, width: 0.5, height: 0.5 });
  });

  it('drawn from a corner that stays where it began, whichever way, and past the picture', () => {
    close(drawCrop({ x: 0.2, y: 0.6 }, { x: 0.5, y: 0.1 }), { x: 0.2, y: 0.1, width: 0.3, height: 0.5 });
    // past the left edge: up to the edge, no wider than from where it began
    close(drawCrop({ x: 0.2, y: 0.2 }, { x: -0.5, y: 0.4 }), { x: 0, y: 0.2, width: 0.2, height: 0.2 });
    // under the smallest side: towards where it is drawn
    close(drawCrop({ x: 0.5, y: 0.5 }, { x: 0.49, y: 0.51 }, min), { x: 0.4, y: 0.5, width: 0.1, height: 0.1 });
    // begun at the very edge: inside
    close(drawCrop({ x: 1, y: 1 }, { x: 1.2, y: 1.2 }, min), { x: 0.9, y: 0.9, width: 0.1, height: 0.1 });
  });

  it('the whole picture is no box; two are the same but for a rounding', () => {
    expect(croppedTo(WholeBox)).toBeUndefined();
    expect(croppedTo({ x: 1e-7, y: 0, width: 1 - 1e-7, height: 1 })).toBeUndefined();
    expect(croppedTo(box)).toBe(box);
    expect(sameCrop(box, { ...box, x: box.x + 1e-12 })).toBe(true);
    expect(sameCrop(box, undefined)).toBe(false);
  });

  it('never off the picture nor under its smallest side: every handle, over boxes that fit neither, near and far', () => {
    const at = [0, 0.02, 0.5, 0.93, 0.98, 1];
    const sides = [0.01, 0.05, 0.5, 1];
    const steps = [-3, -0.4, -0.02, 0, 0.02, 0.4, 3];
    const bad: string[] = [];
    const check = (b: CropBox, what: string) => {
      const e = 1e-12;
      const ok =
        b.x >= 0 &&
        b.y >= 0 &&
        b.x + b.width <= 1 + e &&
        b.y + b.height <= 1 + e &&
        b.width >= 0.1 - e &&
        b.height >= 0.1 - e;
      if (!ok) bad.push(`${what}: ${JSON.stringify(b)}`);
    };
    for (const x of at)
      for (const width of sides) {
        const from = { x, y: 1 - x, width, height: width };
        for (const h of [...CropHandles, 'move'] as const)
          for (const dx of steps)
            for (const dy of steps) check(dragCrop(from, h, dx, dy, min), `${x} ${width} ${h} ${dx} ${dy}`);
        for (const y of [-1, ...at, 2]) check(drawCrop({ x, y }, { x: width, y: x }, min), `draw ${x} ${y}`);
        for (const px of [0, 5, 5000])
          check(clampCrop(growCrop(from, px, { width: 100, height: 50 }), min), `grow ${x} ${width} ${px}`);
        const grown = growCrop(from, 5, { width: 100, height: 50 });
        expect(grown.x + grown.width).toBeLessThanOrEqual(1 + 1e-12);
        expect(Math.min(grown.width, grown.height)).toBeGreaterThan(0);
      }
    expect(bad).toEqual([]);
    // a picture with no size: the whole of it, a number
    expect(cropMin(0, { width: 0, height: 0 })).toEqual({ x: 1, y: 1 });
  });

  it('grown by pixels inside the picture; in its pixels, whole; as a place over it', () => {
    const size = { width: 1000, height: 500 };
    close(growCrop({ x: 0.5, y: 0.5, width: 0.5, height: 0.25 }, 50, size), {
      x: 0.45,
      y: 0.4,
      width: 0.55,
      height: 0.45,
    });
    // neighbours share an edge: its place is rounded, not its length
    expect(cropPixels({ x: 0.0005, y: 0, width: 0.0005, height: 1 }, size)).toEqual({
      x: 1,
      y: 0,
      width: 0,
      height: 500,
    });
    expect(cropStyle(box)).toBe('left: 20%; top: 20%; width: 50%; height: 50%');
  });
});
