/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { State } from '@molstar/core/reactive';
import {
  cancelFrameCallback,
  DomHost,
  observeResize,
  onCleanup,
  requestFrameCallback,
  setAttr,
} from '../../dom/index.js';

/** Cut off by more than rounding (scrollWidth rounds a fractional width up, clientWidth down). */
export const isCut = (el: Element) => el.scrollWidth > el.clientWidth + 1;

/**
 * One line whose actions drop their words first (status §2, One line): `el` is `data-compact` (its actions icon only,
 * by its style) while `whole()` is false with their words, and again with them dropped. Measured, not estimated: one
 * forced layout while the words show, two while icon only. Again when the caller's `refit` says what it shows changed
 * (a microtask), and when the room it has does, once a frame: every box it sits in up to the page's is observed (a
 * stage's row sizes to its content and never sees the room it gains). `drop(n)`: once icon only does not fit either,
 * the last `n` are left out, one more until it fits (a layout each); false when no more can be. Called in a scope;
 * returns `refit`.
 */
export function fitCompact(
  el: HTMLElement,
  whole: () => boolean,
  compact: State<boolean>,
  drop?: (n: number) => boolean,
): () => void {
  const fit = () => {
    // no layout read while it is not drawn (a host's other form shows): its boxes resize as it shows again
    if (!el.isConnected || el.closest('[hidden]')) return;
    if (!compact.value && whole()) return;
    setAttr(el, 'data-compact', false);
    drop?.(0);
    const fits = whole();
    setAttr(el, 'data-compact', fits ? false : '');
    compact.set(!fits);
    if (!fits && drop) for (let n = 1; !whole() && drop(n); n++);
  };
  let fitting = false;
  const refit = () => {
    if (fitting) return;
    fitting = true;
    DomHost.queueMicrotask(() => {
      fitting = false;
      fit();
    });
  };
  // a resize: once a frame (a drag of a splitter resizes every frame), never in the observer's own turn (its loop)
  let resizing = 0;
  onCleanup(() => cancelFrameCallback(resizing));
  const resized = () => {
    if (resizing) return;
    resizing = requestFrameCallback(() => {
      resizing = 0;
      fit();
    });
  };
  const resize = observeResize(undefined, resized);
  DomHost.queueMicrotask(() => {
    for (let box = boxAbove(el); box; box = boxAbove(box)) resize?.observe(box);
  });
  return refit;
}

const boxAbove = (el: Element): Element | null =>
  el.parentElement ?? ((el.parentNode as ShadowRoot | null)?.host as Element | undefined) ?? null;
