/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { DomHost, on, requireScope } from '../dom/index.js';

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
 * A guard on `target`, in the current scope: its listeners attached once (the capture phase on the target, and on the
 * window, where a canvas follows its drags); the press's own `pointerdown` is the caller's to stop.
 */
export function pressGuard(target: Element): PressGuard {
  const scope = requireScope('pressGuard');
  const doc = target.ownerDocument;
  const win: EventTarget = doc.defaultView ?? doc;
  let kept = -1;
  let ending: unknown;
  const giveBack = () => {
    if (ending !== undefined) DomHost.clearTimeout(ending);
    ending = undefined;
    kept = -1;
  };
  const stop = (e: Event) => {
    if (kept < 0) return;
    if ('pointerId' in e && e.type.startsWith('pointer')) {
      const p = e as PointerEvent;
      if (p.pointerId !== kept) return;
      // its release lost (a mouse moving with no button): the canvas's again
      if (p.type === 'pointermove' && p.buttons === 0 && p.pointerType === 'mouse') return giveBack();
    } else if (e.cancelable) e.preventDefault();
    e.stopPropagation();
  };
  for (const type of Kept) on(target, type, stop, { capture: true, passive: false });
  for (const type of ['mousemove', 'mouseup'])
    on(
      win,
      type,
      (e) => {
        if (kept >= 0) e.stopImmediatePropagation();
      },
      { capture: true },
    );
  // its release: what the browser sends for it (a touch's end, a mouse's, the click) comes in the same task
  for (const type of ['pointerup', 'pointercancel'])
    on<PointerEvent>(
      win,
      type,
      (e) => {
        if (e.pointerId === kept) ending ??= DomHost.setTimeout(giveBack, 0);
      },
      { capture: true },
    );
  scope.onActive((active) => {
    if (!active) giveBack();
  });
  return {
    get kept() {
      return kept;
    },
    keep(pointerId) {
      giveBack();
      kept = pointerId;
    },
    giveBack,
  };
}
