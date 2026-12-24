/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a list's browser fixture measures of the keyboard's focus (`*.fixture.tsx`, in the page), and the rule its case
// holds it to (`*.browser.ts`): a focused row draws its ring whole, inset in the row (styles §8.5).

/** A focused element's ring, in px. */
export interface FocusRing {
  /** The focused element's text. */
  readonly on: string;
  readonly style: string;
  readonly width: number;
  readonly offset: number;
  /** The least room between the ring's outer edge and a clipping box's edge (negative: cut off by that much). */
  readonly room: number;
  /** The row's height. */
  readonly height: number;
}

/** The next animation frame. */
export const nextFrame = () => new Promise<number>((done) => requestAnimationFrame(done));

/** Where the focused element's ring is drawn: its outer edge against each box that clips it, in px (≥ 0: inside). */
export function focusRing(): FocusRing {
  const el = document.activeElement as HTMLElement | null;
  if (!el || el === document.body) throw new Error('nothing focused');
  const cs = getComputedStyle(el);
  const width = cs.outlineStyle === 'none' ? 0 : Number.parseFloat(cs.outlineWidth);
  const offset = Number.parseFloat(cs.outlineOffset);
  const r = el.getBoundingClientRect();
  const grow = offset + width;
  const outer = { left: r.left - grow, top: r.top - grow, right: r.right + grow, bottom: r.bottom + grow };
  let room = Number.POSITIVE_INFINITY;
  for (let p = el.parentElement; p; p = p.parentElement) {
    const s = getComputedStyle(p);
    if (s.overflowX === 'visible' && s.overflowY === 'visible' && s.clipPath === 'none' && s.contain === 'none')
      continue;
    const b = p.getBoundingClientRect();
    const clip = {
      left: b.left + p.clientLeft,
      top: b.top + p.clientTop,
      right: b.left + p.clientLeft + p.clientWidth,
      bottom: b.top + p.clientTop + p.clientHeight,
    };
    room = Math.min(
      room,
      outer.left - clip.left,
      outer.top - clip.top,
      clip.right - outer.right,
      clip.bottom - outer.bottom,
    );
  }
  return { on: el.textContent ?? '', style: cs.outlineStyle, width, offset, room, height: r.height };
}
