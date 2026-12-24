/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { DomHost, onCleanup, requireScope } from '../dom/index.js';

// A press kept from a canvas until its release (stage §3.4, §2 Idle): what the browser sends for it never reaches what is
// under `target`, a Mol* canvas's mouse and touch events included.

/** What a press sends that a canvas may follow, past its `pointerdown`. */
const Kept = [
  'pointermove',
  'pointerup',
  'pointercancel',
  'mousedown',
  'touchstart',
  'touchmove',
  'touchend',
  'touchcancel',
  'click',
  'auxclick',
  'dblclick',
  'contextmenu',
  // a zoom under a stroke would move what its points are of (Safari's trackpad pinch is a `gesture*`)
  'wheel',
  'gesturestart',
  'gesturechange',
  'gestureend',
];

export interface PressGuard {
  /** The pointer kept; -1: none. */
  readonly kept: number;
  /** Keeps the press of `pointerId` from what is under the target, until its release. */
  keep(pointerId: number): void;
  /** Lets go now (a second finger: the canvas has both). */
  giveBack(): void;
}

/**
 * A guard on `target`, in the current scope. Its listeners are attached while a press is kept, and only then (the
 * capture phase on the target, and on the window, where a canvas follows its drags): a move while nothing is kept costs
 * nothing. The press's own `pointerdown` is the caller's to stop.
 */
export function pressGuard(target: Element): PressGuard {
  const scope = requireScope('pressGuard');
  const doc = target.ownerDocument;
  const win: EventTarget = doc.defaultView ?? doc;
  let kept = -1;
  let ending: unknown;
  let listening: AbortController | undefined;
  const giveBack = () => {
    if (ending !== undefined) DomHost.clearTimeout(ending);
    ending = undefined;
    kept = -1;
    listening?.abort();
    listening = undefined;
  };
  /** Its release lost (a mouse moving with no button, outside the window too): the canvas's again. */
  const lost = (p: PointerEvent) => p.pointerId === kept && p.pointerType === 'mouse' && p.buttons === 0;
  const stop = (e: Event) => {
    if (kept < 0) return;
    if ('pointerId' in e && e.type.startsWith('pointer')) {
      const p = e as PointerEvent;
      if (p.pointerId !== kept) return;
      if (p.type === 'pointermove' && lost(p)) return giveBack();
    } else if (e.cancelable) e.preventDefault();
    e.stopPropagation();
  };
  const swallow = (e: Event) => {
    if (kept >= 0) e.stopImmediatePropagation();
  };
  const moved = (e: Event) => {
    if (lost(e as PointerEvent)) giveBack();
  };
  // its release: what the browser sends for it (a touch's end, a mouse's, the click) comes in the same task
  const released = (e: Event) => {
    if ((e as PointerEvent).pointerId === kept) ending ??= DomHost.setTimeout(giveBack, 0);
  };
  const listen = () => {
    listening = new AbortController();
    const signal = listening.signal;
    for (const type of Kept) target.addEventListener(type, stop, { capture: true, passive: false, signal });
    // before the mouse events that follow it: a move with no button lets go, so they are the canvas's again
    win.addEventListener('pointermove', moved, { capture: true, signal });
    for (const type of ['mousemove', 'mouseup']) win.addEventListener(type, swallow, { capture: true, signal });
    for (const type of ['pointerup', 'pointercancel']) win.addEventListener(type, released, { capture: true, signal });
  };
  scope.onActive((active) => {
    if (!active) giveBack();
  });
  onCleanup(giveBack);
  return {
    get kept() {
      return kept;
    },
    keep(pointerId) {
      giveBack();
      kept = pointerId;
      listen();
    },
    giveBack,
  };
}
