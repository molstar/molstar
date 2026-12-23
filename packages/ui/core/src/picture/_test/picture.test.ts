/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import {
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
  DefaultPrintSize,
  lengthPixels,
  mostDpi,
  NamedSizes,
  printPixels,
  shownLength,
  sizeProblem,
  toMm,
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

  it('a print size is kept in mm: shown and typed in either unit, its pixels at its dots an inch', () => {
    expect(printPixels(DefaultPrintSize)).toEqual({ width: 2126, height: 1417 });
    expect(shownLength(180, 'in')).toBe(7.09);
    expect(shownLength(180.04, 'mm')).toBe(180);
    expect(toMm(1, 'in')).toBe(25.4);
    expect(toMm(120, 'mm')).toBe(120);
    // typed in inches: exact at half pixels too, no trip through mm
    expect(lengthPixels(7.5, 'in', 300)).toBe(2250);
    expect(lengthPixels(20, 'mm', 254)).toBe(200);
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
    const print = { width: 1000, height: 1000, dpi: 600 };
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
