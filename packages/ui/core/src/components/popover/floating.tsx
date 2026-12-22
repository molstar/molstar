/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The floating layer, apart from the select that most uses it: a part that only floats (a popover, a toolbar's menu)
// loads it without the select's list and field.

import { type Child, frames, isInside, observeResize, on } from '../../dom/index.js';
import { scaleOf } from './scale.js';
import { classes } from './_generated/floating.module.css.js';

/** What a list's keys move through (an option that can be picked, a group's head). */
export const Navigable = '[role="option"]:not([aria-disabled="true"]), [data-group-head]';

/** A select's list is never taller (select.module.css, `.withSearch`): with this much room or more it needs no cap. */
const ListHeight = 276;
/** The least room a list is given, px (three rows): in a window shorter still it covers its anchor. */
const LeastRoom = 80;

/**
 * What floats over the layout in the top layer (a manual popover), so no panel's clipping or fade cuts it, at least as
 * wide as its anchor; it follows the anchor as things scroll or resize, or as it moves by itself (its bar laid out
 * again by what the menu ran). `below` (default): under the anchor (above it
 * when there is no room below). `over`: a select's options over their field, the current option (`aria-selected`)
 * centered on the anchor so its text lies on the field's (the option rows write at the control inset, as the field);
 * set once, when it opens: it then keeps that place by the anchor (a fold opened in it grows it downward). `above`:
 * over the anchor (under it when there is no room above). `left`, `right`: beside the anchor (a toolbar's menu, a
 * submenu), flipped to the other side where it would leave the window; not widened to the anchor. `below` and `above`
 * give an options list the room on the side taken (`--msui-floating-room`): it scrolls in that, never over the anchor,
 * opened with the option focused about its middle, and it keeps that side while its options change (a search): the side
 * is chosen again only when the anchor moved or the window resized.
 */
export function Floating(props: {
  anchor: HTMLElement;
  children: Child;
  /**
   * Its edge that lines up with the anchor's: `start` (left, or top beside it; the default) or `end` (a menu from a
   * button at the right).
   */
  align?: 'start' | 'end';
  placement?: 'below' | 'over' | 'above' | 'left' | 'right';
  /** Its distance from the anchor, px (default 2): `below`, `above`, `left`, `right`. */
  gap?: number;
  /**
   * How far its aligned edge lies past the anchor's, outward, px (default 0): a menu whose rows' icons line up with
   * the button's (the menu's padding).
   */
  shift?: number;
  /**
   * The column it belongs to (`below`, `above`): it takes the column's left edge and width instead of lining up with
   * the anchor, so a panel opened from a header covers its panel and nothing past it.
   */
  column?: HTMLElement;
}) {
  const placement = props.placement ?? 'below';
  const beside = placement === 'left' || placement === 'right';
  const gap = props.gap ?? 2;
  const shift = props.shift ?? 0;
  const el = (
    <div
      class={classes.floating}
      attr:popover="manual"
      data-floating=""
      data-placement={placement}
      data-column={props.column ? '' : undefined}
    >
      {props.children}
    </div>
  ) as HTMLElement;
  anchors.set(el, props.anchor);
  // At least as wide as the anchor, as wide as its options need: written only when the anchor's width changes, so a
  // scroll or resize reads the layout once and then writes (no layout forced after a write).
  let minWidth = -1;
  let columnWidth = -1;
  // An options list itself (`data-floating-list`): what is given a room and keeps its side.
  const isList = !beside && placement !== 'over' && !!el.firstElementChild?.hasAttribute('data-floating-list');
  // The room a list was given last, px as laid out; none while there is enough for any.
  let room: number | undefined;
  // The side taken (`below`, `above`), and the anchor's place and the window's height it was chosen for.
  let under: boolean | undefined;
  let chosenTop = 0;
  let chosenBottom = 0;
  let chosenWindow = 0;
  // `over`: its top from the anchor's, measured once on opening.
  let overOffset: number | undefined;
  // Where the anchor was when it was placed last.
  let placedX = 0;
  let placedY = 0;
  const place = () => {
    const r = props.anchor.getBoundingClientRect();
    placedX = r.left;
    placedY = r.top;
    // Under a scaled root (styles §10): drawn at its scale from its corner, so its box as laid out is `k` times that on
    // screen: the places below use the drawn size, and a width given is the layout's.
    const ui = props.anchor.closest<HTMLElement>('.msui-root');
    const k = ui ? scaleOf(ui) : 1;
    const scaled = el.style.transform !== '';
    if (k !== 1) {
      el.style.transformOrigin = '0 0';
      el.style.transform = `scale(${k})`;
    } else if (scaled) {
      el.style.transformOrigin = '';
      el.style.transform = '';
    }
    const column = !beside && props.column?.isConnected ? props.column.getBoundingClientRect() : undefined;
    if (column && column.width !== columnWidth) {
      columnWidth = column.width;
      el.style.width = `${column.width / k}px`;
    } else if (!column && !beside && r.width !== minWidth) {
      minWidth = r.width;
      el.style.minWidth = `${r.width / k}px`;
    }
    let h = el.offsetHeight * k;
    const w = el.offsetWidth * k;
    let top: number;
    let left: number;
    let side = 'over';
    if (beside) {
      // Its side, or the other where it would leave the window and the other has more room.
      const right = window.innerWidth - r.right;
      const onRight = placement === 'right' ? right >= w + 8 || right >= r.left : !(r.left >= w + 8 || r.left >= right);
      left = onRight ? r.right + gap : r.left - gap - w;
      side = onRight ? 'right' : 'left';
      top = props.align === 'end' ? r.bottom - h + shift : r.top - shift;
    } else {
      if (placement === 'over') {
        if (overOffset === undefined) overOffset = measureOver(el, r);
        top = r.top + overOffset;
      } else {
        const below = window.innerHeight - r.bottom;
        const moved = r.top !== chosenTop || r.bottom !== chosenBottom || window.innerHeight !== chosenWindow;
        if (under === undefined || !isList || moved) {
          // a list cut to its room wants more than its height says
          const want = (room === undefined ? h : Math.max(h, ListHeight * k)) + 8;
          const fitsBelow = below >= want || below >= r.top;
          const fitsAbove = r.top >= want || r.top >= below;
          under = placement === 'above' ? !fitsAbove : fitsBelow;
          chosenTop = r.top;
          chosenBottom = r.bottom;
          chosenWindow = window.innerHeight;
        }
        // Written (and the height read again) only when the room runs short, so a scroll elsewhere forces no layout.
        const free = ((under ? below : r.top) - gap - 8) / k;
        const given = isList && free < ListHeight ? Math.max(LeastRoom, free) : undefined;
        if (given !== room) {
          room = given;
          if (given === undefined) el.style.removeProperty('--msui-floating-room');
          else el.style.setProperty('--msui-floating-room', `${given}px`);
          h = el.offsetHeight * k;
        }
        top = under ? r.bottom + gap : r.top - h - gap;
        side = under ? 'below' : 'above';
      }
      left = column ? column.left : props.align === 'end' ? r.right - w + shift : r.left - shift;
    }
    // The side it took (a flip counts), for its entrance (styles §7.1); written when it changes.
    if (el.dataset.side !== side) el.dataset.side = side;
    // Its anchor scrolled out of the window (a long page): hidden until the anchor is back, never kept on screen
    // without it (the clamp below would pin it to the window's edge, over unrelated content).
    // A box with no layout (an anchor not laid out, jsdom) says nothing about where it is.
    const away =
      (r.width > 0 || r.height > 0) &&
      (r.bottom <= 0 || r.top >= window.innerHeight || r.right <= 0 || r.left >= window.innerWidth);
    if (el.hidden !== away) el.hidden = away;
    // Kept on screen: one that grew past the bottom (a submenu opened in place) moves up, over its anchor if it must.
    el.style.left = `${Math.max(8, Math.min(left, window.innerWidth - 8 - w))}px`;
    el.style.top = `${Math.max(4, Math.min(top, window.innerHeight - 8 - h))}px`;
  };
  // A scroll of its own list does not move the anchor (the listener captures every element's scroll).
  const onScroll = (e: Event) => {
    if (!isInside(e, el)) place();
  };
  queueMicrotask(() => {
    if (!el.isConnected) return;
    el.showPopover?.();
    place();
    // The list focused its current option while still hidden (that does nothing): now that it shows, again.
    const option = el.querySelector<HTMLElement>('[aria-selected="true"]:not([aria-disabled="true"])');
    // `over` brought it into view as it was measured
    if (option && isList) toMiddle(option, el);
    (
      option ??
      el.querySelector<HTMLElement>(Navigable) ??
      el.querySelector<HTMLElement>('[role="listbox"][tabindex]')
    )?.focus({ preventScroll: true });
  });
  on(window, 'scroll', onScroll, { capture: true });
  on(window, 'resize', place);
  // The anchor moved with nothing scrolled or resized (its bar laid out again by what the menu ran, a panel sliding): no
  // event tells it, so its place is read once a frame, only while this is open and shown.
  const follow = frames(() => {
    follow.request();
    if (!el.isConnected || !props.anchor.isConnected) return;
    const r = props.anchor.getBoundingClientRect();
    if (r.left !== placedX || r.top !== placedY) place();
  });
  follow.request();
  // Its content grew or shrank (a menu's entry opened its sub-entries), or its anchor or column did (a panel resized: it
  // is never wider than its column): placed again, after that layout.
  const resized = observeResize(el, () => {
    if (el.isConnected) place();
  });
  resized?.observe(props.anchor);
  if (props.column) resized?.observe(props.column);
  return el;
}

/** Each floating layer's anchor. */
const anchors = new WeakMap<Element, HTMLElement>();

/** The anchor of the `Floating` that `el` is in, if any. */
export function floatingAnchor(el: Element): HTMLElement | undefined {
  const layer = el.closest('[popover]');
  return layer ? anchors.get(layer) : undefined;
}

/** Scrolls `option` to the middle of its list, as far as the list scrolls: the viewport scrolled, if any. */
function toMiddle(option: HTMLElement, el: HTMLElement): HTMLElement | undefined {
  for (let p = option.parentElement; p && p !== el; p = p.parentElement) {
    if (p.scrollHeight <= p.clientHeight + 1) continue;
    const vr = p.getBoundingClientRect();
    const or = option.getBoundingClientRect();
    p.scrollTop += or.top - vr.top - (vr.height - or.height) / 2;
    return p;
  }
  return undefined;
}

/**
 * Where an `over` list goes, from its anchor's top: the current option (else the first) scrolled to the middle of its
 * list, then centered on the anchor. Read once, on opening (the layout of a list just shown).
 */
function measureOver(el: HTMLElement, anchor: DOMRect): number {
  const option =
    el.querySelector<HTMLElement>('[aria-selected="true"]') ?? el.querySelector<HTMLElement>('[role=option]');
  if (!option) return anchor.height + 2;
  // Its scrolling viewport (a long list).
  const viewport = toMiddle(option, el);
  const o = option.getBoundingClientRect();
  const r = el.getBoundingClientRect();
  let offset = anchor.height / 2 - (o.top - r.top + o.height / 2);
  // Past the window's edge: the list scrolls instead, as far as it can, so the option stays on the field (`place`
  // keeps it on screen, and what the scroll could not take moves it off the field).
  if (viewport) {
    const top = anchor.top + offset;
    const excess = top < 4 ? top - 4 : Math.max(0, top + r.height - (window.innerHeight - 8));
    if (excess !== 0) {
      const before = viewport.scrollTop;
      viewport.scrollTop = before - excess;
      offset += viewport.scrollTop - before;
    }
  }
  return offset;
}
