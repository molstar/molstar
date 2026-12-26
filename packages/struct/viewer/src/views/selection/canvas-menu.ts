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
// right press released (or cancelled) off the canvas is forgotten: the next `contextmenu` (the menu key's) is no
// press's.

import { isClickMove } from '@molstar/core/util/input/click-slop';
import { longPress } from '@molstar/ui/dom';
import { isMenuKey } from '@molstar/ui/keys/keys';

export interface MenuPoint {
  readonly x: number;
  readonly y: number;
}

/** Calls `open` on a right click on `el` (not a drag past `slopPx`); returns the listeners' removal. */
export function rightClick(el: HTMLElement, slopPx: number, open: (at: MenuPoint) => void): () => void {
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
      if (isClick()) open({ x: e.clientX, y: e.clientY });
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
    press = undefined;
    if (click) open({ x: e.clientX, y: e.clientY });
  };
  // after the canvas's own `up` (bubbling): a press still down was released elsewhere
  const away = () => {
    if (!press?.down) return;
    press = undefined;
    pending = false;
  };
  const doc = el.ownerDocument;
  el.addEventListener('pointerdown', down);
  el.addEventListener('pointermove', move);
  el.addEventListener('pointerup', up);
  el.addEventListener('contextmenu', menu);
  doc.addEventListener('pointerup', away);
  doc.addEventListener('pointercancel', away);
  return () => {
    doc.removeEventListener('pointerup', away);
    doc.removeEventListener('pointercancel', away);
    el.removeEventListener('pointerdown', down);
    el.removeEventListener('pointermove', move);
    el.removeEventListener('pointerup', up);
    el.removeEventListener('contextmenu', menu);
  };
}

export interface MenuGestures {
  /** How far a right press may travel and still be a click (CSS px). */
  readonly slopPx: number;
  /** At a client point: a right click, or a press held on touch (`held`). `false`: the held press is not taken. */
  open(at: MenuPoint, held: boolean): void | false;
  /** The menu key or Shift+F10 (macOS sends no `contextmenu` for it) while `focus` has the focus. */
  key(): void;
  /** What takes the focus for `el` (default itself), read at each key. */
  focus?(): Element | undefined;
}

/** The ways to the menu of what `el` draws: a right click, a press held on touch, the menu key; returns their removal. */
export function menuGestures(el: HTMLElement, g: MenuGestures): () => void {
  const offRight = rightClick(el, g.slopPx, (at) => void g.open(at, false));
  // iOS sends no `contextmenu`: `@molstar/ui`'s one gesture
  const offPress = longPress(el, { onPress: (at) => g.open(at, true) });
  const keydown = (e: KeyboardEvent) => {
    if (e.defaultPrevented || !isMenuKey(e) || e.composedPath()[0] !== (g.focus?.() ?? el)) return;
    e.preventDefault();
    g.key();
  };
  // what has the focus around `el` is not there yet as `el` is made: heard at the document; else at `el`, before what it
  // stands in has a menu of its own
  const at: EventTarget = g.focus ? el.ownerDocument : el;
  at.addEventListener('keydown', keydown as (e: Event) => void);
  return () => {
    offRight();
    offPress();
    at.removeEventListener('keydown', keydown as (e: Event) => void);
  };
}
