/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A crop (picture §3), DOM-free: a box in fractions of the picture, so a change of the picture's size keeps it, moved and
// resized inside the picture, never under a smallest side. What draws and drags it is `components/crop`.

import { clamp } from '@molstar/core/math/interpolate';
import type { PictureSize } from './size.js';

/** A crop: fractions of the picture, from its top left. No box is the whole picture. */
export interface CropBox {
  readonly x: number;
  readonly y: number;
  readonly width: number;
  readonly height: number;
}

/** The smallest box, a fraction an axis (`cropMin`: from pixels). */
export interface CropMin {
  readonly x: number;
  readonly y: number;
}

/** The whole picture as a box: where a resize starts with no box. */
export const WholeBox: CropBox = { x: 0, y: 0, width: 1, height: 1 };

const NoMin: CropMin = { x: 0, y: 0 };

/** `side` pixels of a picture as the smallest box (the whole of a side smaller than that). */
export const cropMin = (side: number, size: PictureSize): CropMin => ({
  x: size.width > side ? side / size.width : 1,
  y: size.height > side ? side / size.height : 1,
});

/** Whether two boxes are the same, but for `eps` of the picture. */
export const sameCrop = (a: CropBox | undefined, b: CropBox | undefined, eps = 1e-9): boolean =>
  a === b ||
  (!!a &&
    !!b &&
    Math.abs(a.x - b.x) < eps &&
    Math.abs(a.y - b.y) < eps &&
    Math.abs(a.width - b.width) < eps &&
    Math.abs(a.height - b.height) < eps);

/** A box as a crop: none when it is the whole picture (within a fraction of a pixel of its edges). */
export const croppedTo = (box: CropBox | undefined): CropBox | undefined =>
  box && sameCrop(box, WholeBox, 1e-5) ? undefined : box;

/** A box kept inside the picture, at least `min` a side. */
export function clampCrop(box: CropBox, min: CropMin = NoMin): CropBox {
  const width = clamp(box.width, min.x, 1);
  const height = clamp(box.height, min.y, 1);
  return { x: clamp(box.x, 0, 1 - width), y: clamp(box.y, 0, 1 - height), width, height };
}

/** What a drag holds: an edge, a corner (the compass), or the box itself (`move`). */
export type CropHandle = 'n' | 's' | 'e' | 'w' | 'ne' | 'nw' | 'se' | 'sw' | 'move';
export const CropHandles: readonly Exclude<CropHandle, 'move'>[] = ['nw', 'n', 'ne', 'e', 'se', 's', 'sw', 'w'];

/**
 * A box dragged by a handle `dx`, `dy` (fractions of the picture): an edge or a corner moves while the opposite ones
 * stay, never past the picture nor under `min` a side; `move` shifts the box, kept inside.
 */
export function dragCrop(box: CropBox, handle: CropHandle, dx: number, dy: number, min: CropMin = NoMin): CropBox {
  if (handle === 'move') return clampCrop({ ...box, x: box.x + dx, y: box.y + dy }, min);
  // an axis no edge of the handle is on stays exactly as it was
  let { x, y, width, height } = box;
  if (handle.includes('w')) {
    const right = box.x + box.width;
    x = Math.min(right - min.x, Math.max(0, box.x + dx));
    width = right - x;
  } else if (handle.includes('e')) width = Math.max(min.x, Math.min(1 - box.x, box.width + dx));
  if (handle.includes('n')) {
    const bottom = box.y + box.height;
    y = Math.min(bottom - min.y, Math.max(0, box.y + dy));
    height = bottom - y;
  } else if (handle.includes('s')) height = Math.max(min.y, Math.min(1 - box.y, box.height + dy));
  // a box that had no room for `min` on that side: shifted inside
  return clampCrop({ x, y, width, height }, min);
}

/**
 * A box drawn from one place to another (fractions; past the picture: at its edge), its corner where it began: at least
 * `min` a side, towards where it is drawn.
 */
export function drawCrop(
  from: { readonly x: number; readonly y: number },
  to: { readonly x: number; readonly y: number },
  min: CropMin = NoMin,
): CropBox {
  const side = (a: number, b: number, least: number) => {
    const start = clamp(a, 0, 1);
    const end = clamp(b, 0, 1);
    const length = Math.max(least, Math.abs(end - start));
    return [end < start ? start - length : start, length] as const;
  };
  const [x, width] = side(from.x, to.x, min.x);
  const [y, height] = side(from.y, to.y, min.y);
  return clampCrop({ x, y, width, height }, min);
}

/** A box with `margin` pixels more on each side, inside the picture. */
export function growCrop(box: CropBox, margin: number, size: PictureSize): CropBox {
  box = clampCrop(box);
  const x = Math.max(0, box.x - margin / size.width);
  const y = Math.max(0, box.y - margin / size.height);
  return {
    x,
    y,
    width: Math.min(1, box.x + box.width + margin / size.width) - x,
    height: Math.min(1, box.y + box.height + margin / size.height) - y,
  };
}

/** A box in the picture's pixels, whole. */
export function cropPixels(box: CropBox, size: PictureSize): CropBox {
  const x = Math.round(box.x * size.width);
  const y = Math.round(box.y * size.height);
  return {
    x,
    y,
    width: Math.round((box.x + box.width) * size.width) - x,
    height: Math.round((box.y + box.height) * size.height) - y,
  };
}

/** A box's place as a style, for whatever is laid over the picture (positioned absolutely in it). */
export function cropStyle(box: CropBox): string {
  const pc = (v: number) => `${+(v * 100).toFixed(3)}%`;
  return `left: ${pc(box.x)}; top: ${pc(box.y)}; width: ${pc(box.width)}; height: ${pc(box.height)}`;
}
