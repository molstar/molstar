/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A view's place remembered in the layout (shell §2, A place kept): `ShellLayout.places`, written as a view leaves a
// window or a band, read as it is shown again. Pure: a function of layouts, so an undo brings a place back with the rest.

import { sameData } from '@molstar/core/util/object';
import { bandOf, bandsOf, findView } from './layout-index.js';
import { clean } from './layout-normalize.js';
import type { DockTarget, KeptPlace, ShellLayout, Side, ViewRef } from './layout-types.js';

type Places = Readonly<Record<ViewRef, KeptPlace>>;

/** The most places kept of instances (`id#key`), the last left: one closed may come again, and never says it will not. */
export const MaxInstancePlaces = 32;

/**
 * `l` with the place `ref` had in `was` remembered: a window's rectangle (floating), what a band it is no longer in had
 * (its edge, mode, order and kept size); none there keeps what was remembered. `moved`: `ref` was put where it is in
 * `l`, so docked there is where it was left (`floats`: said of a view never floated too, one whose home is a window).
 */
export function remembered(l: ShellLayout, ref: ViewRef, was: ShellLayout, moved = false, floats = false): ShellLayout {
  const before = l.places?.[ref];
  const from = findView(was, ref);
  const band = from && !bandOf(l, ref) ? bandOf(was, ref) : undefined;
  let p: KeptPlace | undefined = before;
  if (from?.window) p = { ...p, floating: true, rect: from.window.rect };
  else if (band) {
    const { edge, mode, size } = band;
    // those left at the edge before it are before it still
    let at = bandsOf(was)
      .filter((b) => b.edge === edge)
      .indexOf(band);
    for (const left of leftAt(l.places, was, ref, edge)) if (left <= at) at++;
    p = clean({ ...p, edge, mode, size, at });
  }
  const now = moved ? findView(l, ref) : undefined;
  if (now?.window) p = { ...p, floating: true, rect: now.window.rect };
  else if (now && (p || floats)) p = { ...p, floating: false };
  if (!p || p === before || sameData(p, before)) return l;
  const places: Record<ViewRef, KeptPlace> = { ...l.places };
  delete places[ref];
  places[ref] = p;
  const instances = Object.keys(places).filter((r) => r.includes('#'));
  for (const old of instances.slice(0, Math.max(0, instances.length - MaxInstancePlaces))) delete places[old];
  return { ...l, places };
}

/** The places (`at`) of the views but `ref` that left a band at `edge` and are in none of `l`'s, in their order. */
const leftAt = (places: Places | undefined, l: ShellLayout, ref: ViewRef, edge: Side): readonly number[] =>
  Object.entries(places ?? {})
    .flatMap(([r, p]) => (r !== ref && p.edge === edge && p.at !== undefined && !bandOf(l, r) ? [p.at] : []))
    .sort((a, b) => a - b);

/** Where `ref`'s band comes back (`moveView`'s target): as it was left while its view takes that edge, else at its first. */
export function bandPlace(
  l: ShellLayout,
  ref: ViewRef,
  edges: readonly Side[],
): Omit<Extract<DockTarget, { kind: 'band' }>, 'kind'> {
  const p = l.places?.[ref];
  const edge = p?.edge ?? edges[0] ?? 'top';
  if (p?.edge && !edges.includes(edge)) return { edge: edges[0] ?? 'top' };
  const { size, mode, at } = p ?? {};
  const index = at === undefined ? undefined : at - leftAt(l.places, l, ref, edge).filter((x) => x < at).length;
  return { edge, size, mode, index };
}

/** `l` with `places` (none: without); the same layout when it has them. */
export function withPlaces(l: ShellLayout, places: Places = {}): ShellLayout {
  if (sameData(places, l.places ?? {})) return l;
  const { places: _, ...rest } = l;
  return Object.keys(places).length ? { ...rest, places } : rest;
}

/** `now` with what a step changed of `before` (to `after`) as it was: what was remembered since stays. */
export function placesUndone(before: Places = {}, after: Places = {}, now: Places = {}): Places {
  const out: Record<ViewRef, KeptPlace> = { ...now };
  for (const ref of new Set([...Object.keys(before), ...Object.keys(after)])) {
    if (sameData(before[ref], after[ref])) continue;
    if (before[ref]) out[ref] = before[ref];
    else delete out[ref];
  }
  return out;
}
