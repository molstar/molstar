/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A view's place remembered in the layout (shell §2, A place kept): `ShellLayout.places`, written as a view leaves a
// window or a band, read as it is shown again. Pure: a function of layouts, so an undo brings a place back with the rest.

import { bandOf, findView } from './layout-index.js';
import type { ShellLayout, KeptPlace, ViewRef } from './layout-types.js';

/**
 * `l` with the place `ref` had in `was` remembered: a window's rectangle (floating), the kept size of a band it is no
 * longer in; none there keeps what was remembered. `moved`: `ref` was put where it is in `l`, so docked there is where
 * it was left (`floats`: said of a view never floated too, one whose home is a window).
 */
export function remembered(l: ShellLayout, ref: ViewRef, was: ShellLayout, moved = false, floats = false): ShellLayout {
  const before = l.places?.[ref];
  const from = findView(was, ref);
  const band = from && !bandOf(l, ref) ? bandOf(was, ref) : undefined;
  let p: KeptPlace | undefined = before;
  if (from?.window) p = { ...p, floating: true, rect: from.window.rect };
  else if (band) p = placeOf(p?.floating, p?.rect, band.size);
  const at = moved ? findView(l, ref) : undefined;
  if (at?.window) p = { ...p, floating: true, rect: at.window.rect };
  else if (at && (p || floats)) p = { ...p, floating: false };
  if (p === before || (p && before && samePlace(p, before))) return l;
  const places = { ...l.places };
  if (p) places[ref] = p;
  else delete places[ref];
  const { places: _, ...rest } = l;
  return Object.keys(places).length ? { ...rest, places } : rest;
}

/** A place of what is known of it; nothing, none. */
export function placeOf(
  floating: boolean | undefined,
  rect: KeptPlace['rect'],
  size: number | undefined,
): KeptPlace | undefined {
  if (floating === undefined && !rect && size === undefined) return undefined;
  return {
    ...(floating !== undefined && { floating }),
    ...(rect && { rect }),
    ...(size !== undefined && { size }),
  };
}

const samePlace = (a: KeptPlace, b: KeptPlace) =>
  a.floating === b.floating &&
  a.size === b.size &&
  (a.rect === b.rect ||
    (!!a.rect &&
      !!b.rect &&
      a.rect.x === b.rect.x &&
      a.rect.y === b.rect.y &&
      a.rect.width === b.rect.width &&
      a.rect.height === b.rect.height));
