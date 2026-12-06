/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The canvas's menu gesture (viewer › Selection, the atom and canvas menus): a right click opens it, a right drag
// (a pan) never does. A right press is a click only within the click slop (`isClickMove`, the canvas's one click rule,
// `config.interaction.clickSlopPx`); the browser's own menu is suppressed on the canvas either way. Where the browser
// sends `contextmenu` at the press (macOS), the menu waits for the release; where at the release (Windows, Linux), it
// opens then if the press did not travel. A touch's menu is the long press's (`longPress`), never `contextmenu`'s. A
// `contextmenu` with no press before it is the menu key's or Shift+F10's (`keyboard`: its menu rings its first row,
// context-menu §3).

import { isClickMove } from '@molstar/core/util/input/click-slop';

export interface MenuPoint {
  readonly x: number;
  readonly y: number;
}

/** How a menu was asked for: from the keyboard (the menu key, Shift+F10: no press before it). */
export interface MenuAsk {
  readonly keyboard: boolean;
}

/** Calls `open` on a right click on `el` (not a drag past `slopPx`); returns the listeners' removal. */
export function rightClick(el: HTMLElement, slopPx: number, open: (at: MenuPoint, ask: MenuAsk) => void): () => void {
  /** The right press: where it went down, how far it travelled, whether it is still down. */
  let press: { x: number; y: number; far: number; down: boolean } | undefined;
  /** `contextmenu` came during the press: open at the release, if it was a click. */
  let pending = false;
  /** The last press was a finger or a pen: its menu is the long press's. */
  let touch = false;
  const isClick = () => !press || isClickMove('pointer', press.far, { pointer: slopPx });

  const down = (e: PointerEvent) => {
    touch = e.pointerType === 'touch' || e.pointerType === 'pen';
    if (e.button !== 2 || touch) return;
    press = { x: e.clientX, y: e.clientY, far: 0, down: true };
    pending = false;
  };
  const move = (e: PointerEvent) => {
    if (!press?.down) return;
    press.far = Math.max(press.far, Math.hypot(e.clientX - press.x, e.clientY - press.y));
  };
  const up = (e: PointerEvent) => {
    if (e.button !== 2 || !press?.down) return;
    press.far = Math.max(press.far, Math.hypot(e.clientX - press.x, e.clientY - press.y));
    press.down = false;
    if (pending) {
      pending = false;
      if (isClick()) open({ x: e.clientX, y: e.clientY }, { keyboard: false });
      press = undefined;
    }
  };
  const menu = (e: MouseEvent) => {
    e.preventDefault();
    if (touch) return;
    if (press?.down) {
      pending = true;
      return;
    }
    const click = isClick();
    const keyboard = !press;
    press = undefined;
    if (click) open({ x: e.clientX, y: e.clientY }, { keyboard });
  };
  el.addEventListener('pointerdown', down);
  el.addEventListener('pointermove', move);
  el.addEventListener('pointerup', up);
  el.addEventListener('contextmenu', menu);
  return () => {
    el.removeEventListener('pointerdown', down);
    el.removeEventListener('pointermove', move);
    el.removeEventListener('pointerup', up);
    el.removeEventListener('contextmenu', menu);
  };
}
