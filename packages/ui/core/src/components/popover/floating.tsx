/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What floats by a part (popover, the specification), as a component: its own layer around what it is given. Apart from
// the select that most uses it: a part that only floats loads it without the select's list and field.

import { type Child, getScope, onCleanup, runInScope } from '../../dom/index.js';
import { classes } from './_generated/floating.module.css.js';
import { float, type FloatOptions } from './float.js';
import { EdgeRoom, type FloatBox, roomOn, sideWithRoom } from './place.js';

/** What a list's keys move through (an option that can be picked, a group's head). */
export const Navigable = '[role="option"]:not([aria-disabled="true"]), [data-group-head]';

/** A select's list is never taller (select.module.css, `.withSearch`): with this much room or more it needs no cap. */
const ListHeight = 276;
/** The least room a list is given, px (three rows): in a window shorter still it covers its anchor. */
const LeastRoom = 80;

export interface FloatingProps {
  /** What it is tied to (popover §1); a function finds it again where a row drawn anew has another button. */
  anchor: HTMLElement | (() => HTMLElement | undefined);
  children: Child;
  /** Its anchor, or its UI, left the document: the owner closes it. Until then it is hidden. */
  onGone?(): void;
  /**
   * Its edge that lines up with the anchor's: `start` (the text's start, or the top beside it; the default) or `end` (a
   * menu from a button at the end).
   */
  align?: 'start' | 'end';
  /**
   * `below` (default), `above`, `left`, `right`: that side of the anchor, the other where it does not fit (popover §2).
   * `over`: a select's options over their field, the current option (`aria-selected`) centered on the anchor so its text
   * lies on the field's (the option rows write at the control inset, as the field); set once, when it opens: it then
   * keeps that place by the anchor (a fold opened in it grows it downward).
   */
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
}

/**
 * What floats over the layout by its anchor (popover §1), at least as wide as it below or above. `below` and `above` give
 * an options list the room on the side taken (`--msui-floating-room`): it scrolls in that, never over the anchor, opened
 * with the option focused about its middle, and it keeps that side while its options change (a search): the side is
 * chosen again only when the anchor moved or the window was resized.
 */
export function Floating(props: FloatingProps) {
  const placement = props.placement ?? 'below';
  const over = placement === 'over';
  const beside = placement === 'left' || placement === 'right';
  const find = typeof props.anchor === 'function' ? props.anchor : undefined;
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
  anchors.set(el, find ?? (() => props.anchor as HTMLElement));
  // An options list itself (`data-floating-list`): what is given a room and keeps its side.
  const isList = !beside && !over && !!el.firstElementChild?.hasAttribute('data-floating-list');
  let settle: FloatOptions['settle'];
  if (over) {
    // its top from the anchor's, measured once, on opening
    let offset: number | undefined;
    settle = ({ anchor }) => {
      offset ??= measureOver(el, anchor);
      return { x: anchor.left, y: anchor.top + offset };
    };
  } else if (isList) settle = listRoom(el, placement as 'below' | 'above');

  let ended = false;
  onCleanup(() => {
    ended = true;
  });
  const scope = getScope()!;
  const place = () =>
    float(el, {
      anchor: props.anchor,
      side: over ? 'below' : placement,
      align: over ? 'start' : (props.align ?? 'start'),
      gap: props.gap ?? 2,
      shift: over ? 0 : (props.shift ?? 0),
      widen: !beside,
      ...(props.column ? { column: props.column } : {}),
      ...(settle ? { settle } : {}),
      gone: () => {
        el.hidden = true;
        props.onGone?.();
      },
    });
  queueMicrotask(() => {
    if (ended || !el.isConnected) return;
    runInScope(scope, place);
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
  return el;
}

/**
 * The side of an options list and the room it is given there (`--msui-floating-room`), written (and its height read
 * again) only when that runs short, so a scroll elsewhere forces no layout. The side is kept until the anchor or the
 * window's height changes.
 */
function listRoom(el: HTMLElement, asked: 'below' | 'above'): NonNullable<FloatOptions['settle']> {
  let room: number | undefined;
  let side: 'below' | 'above' | undefined;
  let chosen = '';
  return ({ anchor, bounds, gap, scale }) => {
    const by = `${anchor.top},${anchor.bottom},${bounds.bottom}`;
    if (!side || by !== chosen) {
      chosen = by;
      const height = el.offsetHeight * scale;
      // a list cut to its room wants more than its height says
      const want = room === undefined ? height : Math.max(height, ListHeight * scale);
      side = sideWithRoom(asked, want, anchor, bounds, gap) as 'below' | 'above';
    }
    const free = roomOn(side, anchor, bounds, gap) / scale;
    const given = free < ListHeight ? Math.max(LeastRoom, free) : undefined;
    if (given !== room) {
      room = given;
      if (given === undefined) el.style.removeProperty('--msui-floating-room');
      else el.style.setProperty('--msui-floating-room', `${given}px`);
    }
    return side;
  };
}

/** Each floating layer's anchor. */
const anchors = new WeakMap<Element, () => HTMLElement | undefined>();

/** The anchor of the `Floating` that `el` is in, if any. */
export function floatingAnchor(el: Element): HTMLElement | undefined {
  const layer = el.closest('[popover]');
  return layer ? anchors.get(layer)?.() : undefined;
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
function measureOver(el: HTMLElement, anchor: FloatBox): number {
  const option =
    el.querySelector<HTMLElement>('[aria-selected="true"]') ?? el.querySelector<HTMLElement>('[role=option]');
  const height = anchor.bottom - anchor.top;
  if (!option) return height + 2;
  // Its scrolling viewport (a long list).
  const viewport = toMiddle(option, el);
  const o = option.getBoundingClientRect();
  const r = el.getBoundingClientRect();
  let offset = height / 2 - (o.top - r.top + o.height / 2);
  // Past the window's edge: the list scrolls instead, as far as it can, so the option stays on the field (`place`
  // keeps it on screen, and what the scroll could not take moves it off the field).
  if (viewport) {
    const top = anchor.top + offset;
    const excess = top < EdgeRoom ? top - EdgeRoom : Math.max(0, top + r.height - (window.innerHeight - EdgeRoom));
    if (excess !== 0) {
      const before = viewport.scrollTop;
      viewport.scrollTop = before - excess;
      offset += viewport.scrollTop - before;
    }
  }
  return offset;
}
