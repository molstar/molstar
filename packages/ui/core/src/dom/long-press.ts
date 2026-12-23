/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { DomHost } from './host.js';

// A press held on touch (dom §6): what a right-click is with a mouse (a context menu). iOS sends no `contextmenu`, and
// Android sends one late; one gesture for every view, so an element's menu opens the same way on every touch screen.

export interface LongPressOptions {
  /** Held this long (ms) without moving past `slopPx`: the press fires. Default 500. */
  readonly ms?: number;
  /** A move past it (px) is a pan or a rotate, never a long press. Default 10 (the touch click slop). */
  readonly slopPx?: number;
  /** The press, at its client point and on what it began. `false`: it is not taken, its `click` and `contextmenu` go on. */
  onPress(at: { readonly x: number; readonly y: number }, target: Element): void | false;
}

/**
 * Makes a touch (or pen) press held on `el` call `onPress` at its point; returns its removal. A mouse is left to its
 * right-click. After it fires, the `contextmenu` and `click` the browser may send for the same press are prevented, so
 * a menu opens once.
 */
export function longPress(el: HTMLElement, options: LongPressOptions): () => void {
  const ms = options.ms ?? 500;
  const slop = options.slopPx ?? 10;
  let timer: unknown;
  let start: [number, number] | undefined;
  let fired = false;
  const stop = () => {
    if (timer !== undefined) DomHost.clearTimeout(timer);
    timer = start = undefined;
  };
  const down = (e: PointerEvent) => {
    stop();
    fired = false;
    if (e.pointerType === 'mouse' || e.isPrimary === false) return;
    const at = { x: e.clientX, y: e.clientY };
    // read now: a shadow root's event says its host once it is over
    const target = e.target as Element;
    start = [at.x, at.y];
    timer = DomHost.setTimeout(() => {
      timer = start = undefined;
      fired = options.onPress(at, target) !== false;
    }, ms);
  };
  const move = (e: PointerEvent) => {
    if (start && Math.hypot(e.clientX - start[0], e.clientY - start[1]) > slop) stop();
  };
  // what the browser sends for the same press after it fired: the menu is open once
  const swallow = (e: Event) => {
    if (!fired) return;
    e.preventDefault();
    e.stopImmediatePropagation();
    if (e.type === 'click') fired = false;
  };
  el.addEventListener('pointerdown', down);
  el.addEventListener('pointermove', move);
  el.addEventListener('pointerup', stop);
  el.addEventListener('pointercancel', stop);
  el.addEventListener('contextmenu', swallow, true);
  el.addEventListener('click', swallow, true);
  return () => {
    stop();
    el.removeEventListener('pointerdown', down);
    el.removeEventListener('pointermove', move);
    el.removeEventListener('pointerup', stop);
    el.removeEventListener('pointercancel', stop);
    el.removeEventListener('contextmenu', swallow, true);
    el.removeEventListener('click', swallow, true);
  };
}
