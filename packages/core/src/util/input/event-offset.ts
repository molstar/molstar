/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

/*
 * This code has been modified from https://github.com/mattdesl/mouse-event-offset,
 * copyright (c) 2014 Matt DesLauriers. MIT License
 */

// A pointer's place in an element's own px (`_spec/README.md` "Points in an element").

import type { Vec2 } from '@molstar/core/math/linear-algebra/3d/vec2';

const rootPosition = { left: 0, top: 0 };

/**
 * How large an element is shown against how it is laid out, on one axis: the box's size over the layout's (a CSS
 * transform, the page's zoom). 1 where either is unknown, and within a pixel, which is the layout size's rounding.
 */
export function shownScale(shown: number, layout: number | undefined): number {
  return layout! > 0 && shown > 0 && Math.abs(shown - layout!) >= 1 ? shown / layout! : 1;
}

/**
 * The window's point (`clientX`, `clientY`) in `element`'s own px, from the corner of its box. An element without a
 * layout size (not an `HTMLElement`) is taken as shown at 1. `scale`, when given, gets the two axes' scales.
 */
export function clientToLocal<T extends Vec2 | [number, number]>(
  out: T,
  element: Element,
  clientX: number,
  clientY: number,
  scale?: Vec2,
): T {
  const rect = element.getBoundingClientRect();
  const { offsetWidth, offsetHeight } = element as Partial<HTMLElement> as HTMLElement;
  const sx = shownScale(rect.width, offsetWidth);
  const sy = shownScale(rect.height, offsetHeight);
  out[0] = (clientX - rect.left) / sx;
  out[1] = (clientY - rect.top) / sy;
  if (scale) {
    scale[0] = sx;
    scale[1] = sy;
  }
  return out;
}

export function eventOffset(out: Vec2, ev: MouseEvent | Touch, target: Element) {
  const cx = ev.clientX || 0;
  const cy = ev.clientY || 0;
  if (isRoot(target)) {
    out[0] = cx - rootPosition.left;
    out[1] = cy - rootPosition.top;
    return out;
  }
  return clientToLocal(out, target, cx, cy);
}

function isRoot(element: Element | Window | Document) {
  return element instanceof Window || element instanceof Document || element === document.body;
}
