/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { deepActiveElement } from './focus.js';
import { DomHost } from './host.js';
import { onCleanup } from './scope.js';

const Pointer = ['pointerdown', 'pointerup', 'pointercancel', 'mousedown', 'click', 'dblclick', 'contextmenu'] as const;
const Keys = ['keydown', 'keyup'] as const;
const isPress = (e: KeyboardEvent) => e.key === 'Enter' || e.key === ' ';

/**
 * The place of `el` takes no press for `ms` once `el` is seen gone (dom §6): one aimed at it and come a moment late does not
 * reach what stands there now. By the pointer where it was; by the keyboard when it had the focus, a key held then until
 * it is let go. For a control that goes by itself (a load's ✕).
 */
export function restPlace(el: HTMLElement, ms = 400): void {
  // Its focus given on in the task it goes in (a tree's next row) was still its own
  let isLeaving = false;
  el.addEventListener('focusout', () => {
    isLeaving = true;
    DomHost.setTimeout(() => (isLeaving = false), 0);
  });
  onCleanup(() => {
    const at = el.getBoundingClientRect();
    const hadFocus = isLeaving || el.contains(deepActiveElement(el.ownerDocument) ?? null);
    const hasPlace = at.width > 0 && at.height > 0;
    if (!hadFocus && !hasPlace) return;
    // the window's capture: before every listener of the page
    const target: EventTarget = el.ownerDocument.defaultView ?? el.ownerDocument;
    let isOver = false;
    /** A press begun within the time is swallowed to its end. */
    let isDown = false;
    let isKeyDown = false;
    const isHeld = () => isDown || isKeyDown;
    const stop = (e: Event) => {
      e.preventDefault();
      e.stopImmediatePropagation();
    };
    const off = () => {
      for (const t of Pointer) target.removeEventListener(t, onPointer, true);
      for (const t of Keys) target.removeEventListener(t, onKey, true);
    };
    /** The press begun there is over. */
    const letGo = () => {
      isDown = false;
      DomHost.clearTimeout(ending);
      if (isOver && !isHeld()) off();
    };
    let ending: unknown;
    const onPointer = (event: Event) => {
      const e = event as MouseEvent;
      // a scroll or a drag begun there ends in no click
      if (e.type === 'pointercancel') return letGo();
      if (e.type === 'pointerup') {
        DomHost.clearTimeout(ending);
        if (isDown) ending = DomHost.setTimeout(letGo, ms);
        return;
      }
      // (another press: the one before is over, its end seen or not)
      if (e.type === 'pointerdown') {
        isDown = false;
        DomHost.clearTimeout(ending);
      }
      const isIn =
        hasPlace && e.clientX >= at.left && e.clientX <= at.right && e.clientY >= at.top && e.clientY <= at.bottom;
      const isStart = e.type === 'pointerdown' || e.type === 'mousedown';
      if (!isDown && (isOver || !isIn)) {
        if (isOver && !isHeld()) off();
        return;
      }
      stop(e);
      if (isStart) isDown = true;
      else if (e.type === 'click') letGo();
    };
    const onKey = (event: Event) => {
      const e = event as KeyboardEvent;
      if (!hadFocus || !isPress(e)) return;
      if (e.type === 'keyup') {
        if (isKeyDown) stop(e);
        isKeyDown = false;
        if (isOver && !isHeld()) off();
      } else if (!isOver || (isKeyDown && e.repeat)) {
        stop(e);
        isKeyDown = true;
      } else off();
    };
    for (const t of Pointer) target.addEventListener(t, onPointer, true);
    for (const t of Keys) target.addEventListener(t, onKey, true);
    // from the paint without it on: the frame that draws what took its place may be the longest there is
    DomHost.requestAnimationFrame(() =>
      DomHost.setTimeout(
        () =>
          DomHost.setTimeout(() => {
            isOver = true;
            if (!isHeld()) off();
          }, ms),
        0,
      ),
    );
  });
}
