/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Where the picture under a crop is on the page (crop §1): its element may be narrower than what it lies in, stand on a
// line of text, or show its picture in a part of itself (`object-fit`).

import type { PictureSize } from '../../picture/size.js';

/** A place on the page, pixels. */
export interface Rect extends PictureSize {
  readonly left: number;
  readonly top: number;
}

/** The picture in `el`: the first image, canvas, video or drawing in it (none: an app that paints `el` itself). */
export const pictureIn = (el: Element): Element | null => el.querySelector('img, canvas, video, svg');

const num = (v: string) => Number.parseFloat(v) || 0;

/** A picture's own pixels, `undefined` for a drawing, which fills its element. */
function ownSize(el: Element): PictureSize | undefined {
  if (el instanceof HTMLImageElement) return { width: el.naturalWidth, height: el.naturalHeight };
  if (el instanceof HTMLVideoElement) return { width: el.videoWidth, height: el.videoHeight };
  if (el instanceof HTMLCanvasElement) return { width: el.width, height: el.height };
  return undefined;
}

/** Where a picture of `own` pixels is in its content box, by `object-fit` and `object-position` (as computed). */
export function fittedRect(box: Rect, own: PictureSize, fit: string, position: string): Rect {
  if (!(own.width > 0 && own.height > 0)) return box;
  const contain = Math.min(box.width / own.width, box.height / own.height);
  let k: number;
  if (fit === 'contain') k = contain;
  else if (fit === 'cover') k = Math.max(box.width / own.width, box.height / own.height);
  else if (fit === 'none') k = 1;
  else if (fit === 'scale-down') k = Math.min(1, contain);
  else return box;
  const width = own.width * k;
  const height = own.height * k;
  const [x = '50%', y = '50%'] = position.split(' ').filter(Boolean);
  const place = (v: string, free: number) => (v.endsWith('%') ? (num(v) / 100) * free : num(v));
  return {
    left: box.left + place(x, box.width - width),
    top: box.top + place(y, box.height - height),
    width,
    height,
  };
}

/** The picture's place on the page, `el`'s own where there is none in it or it is not laid out. */
export function pictureRect(el: Element, picture: Element | null): Rect {
  const r = picture?.getBoundingClientRect();
  if (!picture || !r?.width || !r.height) return el.getBoundingClientRect();
  const own = ownSize(picture);
  if (!own) return r;
  const s = getComputedStyle(picture);
  // the page may show it scaled: its lengths are its own pixels, the rect the page's
  const scale = r.width / ((picture as HTMLElement).offsetWidth || r.width);
  const left = (num(s.borderLeftWidth) + num(s.paddingLeft)) * scale;
  const top = (num(s.borderTopWidth) + num(s.paddingTop)) * scale;
  const right = (num(s.borderRightWidth) + num(s.paddingRight)) * scale;
  const bottom = (num(s.borderBottomWidth) + num(s.paddingBottom)) * scale;
  const content = {
    left: (r.left + left) / scale,
    top: (r.top + top) / scale,
    width: (r.width - left - right) / scale,
    height: (r.height - top - bottom) / scale,
  };
  const p = fittedRect(content, own, s.objectFit, s.objectPosition);
  return { left: p.left * scale, top: p.top * scale, width: p.width * scale, height: p.height * scale };
}
