/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a browser case measures of the blocks over a stage (styles §6, stage §3.2), in the page: every element with a
// floating shadow, its box, its edge, whether it sits in another, and the room what clips it leaves its shadow.

/** A raised block as drawn (px from the root's corner). */
export interface DrawnBlock {
  /** Its `data-*` name (the nearest segment or the attribute asked for), else its class. */
  readonly name: string;
  readonly left: number;
  readonly top: number;
  readonly right: number;
  readonly bottom: number;
  readonly height: number;
  readonly radius: string;
  readonly shadow: string;
  readonly background: string;
  /** Inside another block: a block in a block. */
  readonly nested: boolean;
  /** The least room (px) left around it by what clips it inside the root: its shadow is cut where that is under 8. */
  readonly room: number;
}

/** The shown elements of `root` with a floating (not only inset) shadow, in document order; `named` finds their names. */
/** It or what holds it (inside the root) is drawn with no opacity: a hidden toolbar, an idle chrome. */
function faded(el: Element, root: Element): boolean {
  for (let e: Element | null = el; e && e !== root; e = e.parentElement)
    if (Number(getComputedStyle(e).opacity) === 0) return true;
  return false;
}

export function blocksIn(root: HTMLElement, named: (el: Element) => string | undefined): DrawnBlock[] {
  const o = root.getBoundingClientRect();
  const found: Element[] = [];
  const out: DrawnBlock[] = [];
  for (const el of root.querySelectorAll('*')) {
    const s = getComputedStyle(el);
    const r = el.getBoundingClientRect();
    if (s.visibility === 'hidden' || faded(el, root)) continue;
    if (s.boxShadow === 'none' || r.width < 1 || r.height < 1 || el.closest('[popover], [role="tooltip"]')) continue;
    // a layer of it outside: its offsets and blur, with no `inset`
    const layers = s.boxShadow.split(/,(?![^(]*\))/);
    if (!layers.some((l) => !l.includes('inset') && !/ 0px 0px 0px 0px/.test(l))) continue;
    let room = Number.POSITIVE_INFINITY;
    for (let p = el.parentElement; p && p !== root; p = p.parentElement) {
      const c = getComputedStyle(p);
      if (c.overflowX === 'visible' && c.overflowY === 'visible') continue;
      const b = p.getBoundingClientRect();
      const margin = c.overflowX === 'clip' ? Number.parseFloat(c.overflowClipMargin) || 0 : 0;
      room = Math.min(room, r.left - b.left + margin, b.right - r.right + margin);
      room = Math.min(room, r.top - b.top + margin, b.bottom - r.bottom + margin);
    }
    out.push({
      name: named(el) ?? el.className.toString(),
      left: r.left - o.left,
      top: r.top - o.top,
      right: r.right - o.left,
      bottom: r.bottom - o.top,
      height: r.height,
      radius: s.borderRadius,
      shadow: s.boxShadow,
      background: s.backgroundColor,
      nested: found.some((f) => f.contains(el)),
      room: Number.isFinite(room) ? Math.round(room * 10) / 10 : 999,
    });
    found.push(el);
  }
  return out;
}
