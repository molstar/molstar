/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The routes to a thing's menu (context-menu §3): a right-click, the menu key, a held press, a row's ⋯; each opens the
// one menu its kind has (`ContextMenus`).

import { DomHost, on } from '../../dom/index.js';
import { DragSlopPx, openContextMenu, openMenuBelow } from './context-menu.js';
import type { ContextMenus } from './routes.js';

/** How long a press is held before it opens the menu (ms): a press, not a click. */
export const HoldMs = 500;

/** Where a menu opens: at a point (client px), or under an element (a row's ⋯: its start edge on the element's). */
export type MenuAt = { readonly x: number; readonly y: number } | { readonly below: Element };

export interface OpenRouteOptions {
  /** Opened from the keyboard: its first row takes the ring (from the pointer, none does). */
  readonly keyboard?: boolean;
  /** The target's own menu, even when it is in the selection. */
  readonly own?: boolean;
  /** The menu closed (not when it re-opens for another step of its path). */
  readonly onClose?: () => void;
}

/** The route menu open now: a menu closing after another opened leaves the other (context-menu §3). */
let current: { readonly token: number; readonly close: () => void } | undefined;
let tokens = 0;

/**
 * Opens a target's menu (context-menu §3): the selection's when it is in the selection, else its kind's; in `root` (a
 * UI root). Closes the route menu open before. Returns its close; none when the target has no menu (the one open stays).
 */
export function openRouteMenu<T>(
  root: HTMLElement,
  menus: ContextMenus<T>,
  target: T,
  at: MenuAt,
  options: OpenRouteOptions = {},
): (() => void) | undefined {
  const menu = menus.resolve(target, options.own);
  if (!menu) return undefined;
  const token = ++tokens;
  current?.close();
  const closed = () => {
    if (current?.token === token) current = undefined;
    options.onClose?.();
  };
  const opts = { ...(menu.title ? { title: menu.title } : {}) };
  const close =
    'below' in at
      ? openMenuBelow(root, at.below, menu.rows, closed, opts)
      : openContextMenu(root, at, menu.rows, closed, opts);
  current = { token, close };
  return close;
}

/** What an event landed on: the thing, and the element a key's menu opens under. */
export interface MenuFound<T> {
  readonly target: T;
  readonly anchor: Element;
}

export interface MenuRoutesOptions {
  /** A held press on a mouse opens the menu too (on touch it always does); default off: right-click is there. */
  readonly hold?: boolean;
  /** How long the press is held; default `HoldMs`. */
  readonly holdMs?: number;
  /** The UI root the menus open in; default the nearest `.msui-root` of `el`, else the document's body. */
  readonly root?: HTMLElement;
}

/**
 * The routes to a thing's menu, delegated on a container (context-menu §3; one listener a list, not one a row):
 * `contextmenu` at the pointer; the menu key and Shift+F10 under `find`'s anchor; a press held `holdMs` within
 * `DragSlopPx` on touch (and, with `hold`, on a mouse), its ending click swallowed so it picks nothing. A right-drag
 * that moved past the slop opens nothing (it panned). `find` maps an event's target to the thing under it, none where
 * there is none. Called in a scope (its listeners are `on`'s); returns the uninstall.
 */
export function installMenuRoutes<T>(
  el: HTMLElement,
  menus: ContextMenus<T>,
  find: (from: EventTarget | null) => MenuFound<T> | undefined,
  options: MenuRoutesOptions = {},
): () => void {
  const root = () => options.root ?? el.closest<HTMLElement>('.msui-root') ?? (el.ownerDocument.body as HTMLElement);
  const holdMs = options.holdMs ?? HoldMs;
  let timer: unknown;
  let start = { x: 0, y: 0 };
  // this press opened the menu by its hold: its click and a touch's own `contextmenu` are the hold's
  let held = false;
  // a right press, and whether it moved past the slop (a pan: its `contextmenu` opens nothing)
  let right: { x: number; y: number } | undefined;
  let panned = false;
  // the menu key opened a menu: the `contextmenu` the browser sends after it is the key's
  let keyed = false;
  const stop = () => {
    if (timer !== undefined) DomHost.clearTimeout(timer);
    timer = undefined;
  };
  const moved = (e: PointerEvent, from: { x: number; y: number }) =>
    Math.hypot(e.clientX - from.x, e.clientY - from.y) > DragSlopPx;

  const offs = [
    on<MouseEvent>(el, 'contextmenu', (e) => {
      const found = find(e.target);
      if (!found) return;
      e.preventDefault();
      if (held || panned || keyed) {
        keyed = false;
        return;
      }
      openRouteMenu(root(), menus, found.target, { x: e.clientX, y: e.clientY });
    }),
    on<KeyboardEvent>(el, 'keydown', (e) => {
      if (e.defaultPrevented || e.isComposing) return;
      const menuKey =
        e.key === 'ContextMenu' || (e.key === 'F10' && e.shiftKey && !e.altKey && !e.ctrlKey && !e.metaKey);
      if (!menuKey) return;
      const found = find(e.target);
      if (!found) return;
      e.preventDefault();
      const r = found.anchor.getBoundingClientRect();
      if (openRouteMenu(root(), menus, found.target, { x: r.left, y: r.bottom }, { keyboard: true })) keyed = true;
    }),
    on<PointerEvent>(el, 'pointerdown', (e) => {
      stop();
      held = panned = keyed = false;
      right = e.button === 2 ? { x: e.clientX, y: e.clientY } : undefined;
      const touch = e.pointerType === 'touch';
      if (!touch && !(options.hold && e.pointerType === 'mouse' && e.button === 0)) return;
      const found = find(e.target);
      if (!found) return;
      start = { x: e.clientX, y: e.clientY };
      timer = DomHost.setTimeout(() => {
        timer = undefined;
        if (openRouteMenu(root(), menus, found.target, start)) held = true;
      }, holdMs);
    }),
    on<PointerEvent>(el, 'pointermove', (e) => {
      if (timer !== undefined && moved(e, start)) stop();
      if (right && !panned && moved(e, right)) panned = true;
    }),
    on(el, 'pointerup', stop),
    on(el, 'pointercancel', stop),
    // the click that ends a hold picks nothing
    on<MouseEvent>(
      el,
      'click',
      (e) => {
        if (!held || e.detail === 0) return;
        held = false;
        e.preventDefault();
        e.stopImmediatePropagation();
      },
      { capture: true },
    ),
  ];
  return () => {
    stop();
    for (const off of offs) off();
  };
}
