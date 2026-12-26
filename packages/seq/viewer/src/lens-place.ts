/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { RulerLay, SectionLayout } from '@molstar/seq-core/render';
import type { LensShown } from './lens.js';
import type { SeqViewer } from './viewer.js';

// Where lenses go over the first viewer (_spec/composition.md "Hover card", A lens): boxes in px, no elements. The
// follower takes the nearest free place to the pointer that covers neither what is pointed at nor a pin; a pin moved is
// kept in the window and off the section.

export interface Box {
  readonly left: number;
  readonly top: number;
  readonly right: number;
  readonly bottom: number;
}

export interface LensSpot {
  readonly left: number;
  readonly top: number;
  readonly side: 'above' | 'below';
}

/** Between a lens and what it stands by, px. */
export const Gap = 6;
/** What a place on the other side costs, and what leaving the one it has does, px of distance. */
const OtherSide = 60;
const Stay = 30;

const overlap = (a: Box, b: Box) =>
  Math.max(0, Math.min(a.right, b.right) - Math.max(a.left, b.left)) *
  Math.max(0, Math.min(a.bottom, b.bottom) - Math.max(a.top, b.top));

const boxAt = (left: number, top: number, w: number, h: number): Box => ({
  left,
  top,
  right: left + w,
  bottom: top + h,
});

export interface FollowPlace {
  /** Where its middle should be: the pointer's cell. */
  readonly x: number;
  readonly width: number;
  readonly height: number;
  /** What it never covers. */
  readonly clear: { readonly top: number; readonly bottom: number };
  readonly within: Box;
  readonly pins: readonly Box[];
  /** Where it is now: a place as good is no reason to move. */
  readonly now?: LensSpot;
}

/** The follower's place: centred on the cell, below, else above, else past or beside the pins. */
export function followPlace(o: FollowPlace): LensSpot {
  const { width: w, height: h, within, pins, now } = o;
  const clamp = (left: number) => Math.max(within.left, Math.min(within.right - w, left));
  const middle = clamp(o.x - w / 2);
  let best: LensSpot | undefined;
  let least = Infinity;
  for (const side of ['below', 'above'] as const) {
    const near = side === 'above' ? o.clear.top - Gap - h : o.clear.bottom + Gap;
    const tops = [near, ...pins.map((p) => (side === 'above' ? p.top - Gap - h : p.bottom + Gap))];
    for (const top of tops) {
      if (side === 'above' ? top > near : top < near) continue;
      for (const at of [middle, ...pins.flatMap((p) => [p.left - Gap - w, p.right + Gap])]) {
        const left = clamp(at);
        const box = boxAt(left, top, w, h);
        let cost = Math.abs(left - middle) + Math.abs(top - near) + (side === 'below' ? 0 : OtherSide);
        if (now && now.side !== side) cost += Stay;
        // out of the window or over a pin only where nothing else is left
        cost += 100 * Math.max(0, within.top - top, box.bottom - within.bottom);
        for (const p of pins) cost += 10 * Math.sqrt(overlap(box, p));
        if (cost < least) {
          least = cost;
          best = { left, top, side };
        }
      }
    }
  }
  return best!;
}

/** A pin's place as moved: in the window, and past the nearer edge of `off` where there is room for it. */
export function pinPlace(
  left: number,
  top: number,
  w: number,
  h: number,
  within: Box,
  off?: Box,
): { left: number; top: number } {
  const x = Math.max(within.left, Math.min(within.right - w, left));
  let y = Math.max(within.top, Math.min(within.bottom - h, top));
  if (off && overlap(boxAt(x, y, w, h), off) > 0) {
    const above = off.top - Gap - h;
    const below = off.bottom + Gap;
    const up = above >= within.top;
    const down = below + h <= within.bottom;
    if (up || down) y = up && (!down || y + h / 2 < (off.top + off.bottom) / 2) ? above : below;
  }
  return { left: x, top: y };
}

/** The section of the first's last layout, by its address. */
export function sectionOf(first: SeqViewer, address: string): SectionLayout | undefined {
  const sections = first.frame?.layout.sections;
  if (sections) for (const s of sections) if (s.section.address === address) return s;
  return undefined;
}

/** The strip a system's positions are on in a section: its block's, or the section's one; −1: none in view. */
function stripOf(s: SectionLayout, system: string): number {
  const { strips } = s.placement;
  const { blocks } = s.section;
  for (let i = 0; i < strips.n; i++) {
    if (!blocks) return i;
    const b = blocks[strips.block[i]];
    if (b && (b.axis.system === system || b.systems.includes(system))) return i;
  }
  return -1;
}

/**
 * What a lens at the pointer stands clear of and its middle, in the first's canvas px: the section, where the window has
 * room for the lens above or below it (`room`), else the track pointed at. In a layout with no
 * line of positions (a ring): a little box at the pointer.
 */
export function clearOf(
  first: SeqViewer,
  shown: LensShown,
  position: number,
  room: (top: number, bottom: number) => boolean,
): { readonly x: number; readonly top: number; readonly bottom: number } | undefined {
  const s = sectionOf(first, shown.section);
  if (!s) return undefined;
  const { pointerX: px, pointerY: py } = first.input;
  if (s.layout.name !== 'tracks') {
    const { box } = s.placement;
    const y = Number.isNaN(py) ? box.y + box.height / 2 : py;
    return { x: Number.isNaN(px) ? box.x + box.width / 2 : px, top: y - 12, bottom: y + 12 };
  }
  const i = stripOf(s, shown.system);
  const axis = i < 0 ? undefined : s.placement.strips.axes[i];
  const x = axis ? (axis.x(position) + axis.x(position + 1)) / 2 : Number.NaN;
  const at = Number.isFinite(x) ? x : Number.isNaN(px) ? first.dataX : px;
  const top = s.y;
  const bottom = s.y + s.height;
  if (room(top, bottom)) return { x: at, top, bottom };
  const track = s.tracks.find((t) => t.box.y <= py && py < t.box.y + t.box.height) ?? s.tracks[0];
  return track ? { x: at, top: track.box.y, bottom: track.box.y + track.box.height } : { x: at, top, bottom };
}

/** A lens's extent on the first: `[x0, x1]` pairs in canvas px, two over a circle's origin; none out of view. */
export function extentOn(first: SeqViewer, shown: LensShown, out: number[]): number[] {
  out.length = 0;
  const s = sectionOf(first, shown.section);
  if (!s || s.layout.name !== 'tracks') return out;
  const i = stripOf(s, shown.system);
  if (i < 0) return out;
  const axis = s.placement.strips.axes[i];
  const add = (a: number, b: number) => {
    if (b <= a) return;
    let x0 = axis.x(a);
    let x1 = axis.x(b);
    if (!Number.isFinite(x0) || !Number.isFinite(x1)) return;
    if (x0 > x1) [x0, x1] = [x1, x0];
    x0 = Math.max(x0, axis.x0);
    x1 = Math.min(x1, axis.x0 + axis.width);
    if (x1 > x0) out.push(x0, x1);
  };
  if (shown.start < shown.end) add(shown.start, shown.end);
  else {
    add(shown.start, first.view.model.value.systems.get(shown.system)?.length ?? shown.start);
    add(0, shown.end);
  }
  return out;
}

/** What is written on a section's top line, as x spans: its first ruler's numbers and its blocks' names. */
export function rulerTaken(s: SectionLayout, out: number[]): void {
  const spans = s.placement.rulerLabels;
  for (let i = 0; spans && i < 2 * (s.placement.rulerLabelN ?? 0); i++) out.push(spans[i]);
  const { strips } = s.placement;
  for (let i = 0; i < strips.n; i++)
    for (const l of s.lays[i * strips.bands] ?? []) {
      if (l.type.name !== 'ruler') continue;
      const lay = l.lay as RulerLay;
      for (let j = 0; j < lay.n; j++) {
        const x = strips.dx[i] + lay.x[j];
        if (lay.shown[j]) out.push(x - lay.widths[j] / 2, x + lay.widths[j] / 2);
      }
    }
}

/**
 * The numbers' places by their extents' middles: each the nearest that covers none of `taken` (x spans: what is
 * written on that line) nor a number before it; where there is no such place, its middle.
 */
export function numberPlaces(
  middles: readonly number[],
  size: number,
  width: number,
  taken: readonly number[] = [],
): number[] {
  const gap = 2;
  const half = size / 2;
  const spans = taken.slice();
  let last = Number.NEGATIVE_INFINITY;
  const out = middles.map((m) => Math.max(half, Math.min(width - half, m)));
  for (const i of middles.map((_, k) => k).sort((a, b) => middles[a] - middles[b])) {
    const at = out[i];
    let best = Number.NaN;
    let from = last;
    const offer = (x: number) => {
      if (x < from) return;
      if (x < half || x > width - half || Math.abs(x - at) >= Math.abs(best - at)) return;
      for (let k = 0; k < spans.length; k += 2) if (x + half > spans[k] - gap && x - half < spans[k + 1] + gap) return;
      best = x;
    };
    const offerAll = () => {
      offer(at);
      for (let k = 0; k < spans.length; k += 2) {
        offer(spans[k] - gap - half);
        offer(spans[k + 1] + gap + half);
      }
    };
    offerAll();
    // no place left on its side of the one before it: on the other
    if (Number.isNaN(best)) {
      from = Number.NEGATIVE_INFINITY;
      offerAll();
    }
    if (!Number.isNaN(best)) out[i] = best;
    last = Math.max(last, out[i]);
    spans.push(out[i] - half, out[i] + half);
  }
  return out;
}
