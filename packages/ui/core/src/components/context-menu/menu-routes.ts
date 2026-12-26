/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The routes to a thing's menu (context-menu §3): a right-click, the menu key, a held press, a row's ⋯; each opens the
// one menu its kind has (`ContextMenus`).

import { KeyPlatform, keyHint, isMenuKey } from '../../keys/keys.js';
import { DomHost, on } from '../../dom/index.js';
import { Glyph } from '../icon/glyph.js';
import { lucideChevronDown } from '../icon/_generated/lucide/chevron-down.js';
import { lucideChevronUp } from '../icon/_generated/lucide/chevron-up.js';
import { classes } from './_generated/title.module.css.js';
import { DragSlopPx, type MenuAt, type MenuClose, openMenu } from './open-menu.js';
import type { ContextMenus, MenuPath } from './routes.js';

/** How long a press is held before it opens the menu (ms): a press, not a click. */
export const HoldMs = 500;

export interface OpenRouteOptions {
  /** Opened from the keyboard: its first row takes the ring (from the pointer, none does). */
  readonly keyboard?: boolean;
  /** The target's own menu, even when it is in the selection. */
  readonly own?: boolean;
  /** A menu opened on `target`, `close` its close: at first, then each step up or down its path. */
  readonly onShow?: (target: unknown, close: MenuClose) => void;
  /** The menu closed (not when it re-opens for another step of its path). */
  readonly onClose?: () => void;
  /** The element it opens from, its theme the menu's (context-menu §5); default the element of `{ below }`, `{ above }`. */
  readonly from?: Element;
  /** The UI root it is put in (default: the one of what it opens from, popover §1). */
  readonly root?: HTMLElement;
}

/** The route menu open now: a menu closing after another opened leaves the other (context-menu §3). */
let current: { readonly token: number; readonly close: () => void } | undefined;
let tokens = 0;

/**
 * Opens a target's menu (context-menu §3): the selection's when it is in the selection, else its kind's.
 * Closes the route menu open before. Returns its close; none when the target has no menu (the one open stays).
 */
export function openRouteMenu<T>(
  menus: ContextMenus<T>,
  target: T,
  at: MenuAt,
  options: OpenRouteOptions = {},
): MenuClose | undefined {
  return openAt(menus, target, at, options);
}

/** `openRouteMenu`, with the path a step keeps (the one it came along: narrowing goes back down it). */
function openAt<T>(
  menus: ContextMenus<T>,
  target: T,
  at: MenuAt,
  options: OpenRouteOptions,
  along?: MenuPath<T>,
): MenuClose | undefined {
  const menu = menus.resolve(target, options.own);
  if (!menu) return undefined;
  const token = ++tokens;
  current?.close();
  // re-opened one step up or down: the caller's close is the last menu's
  let stepped = false;
  let offKeys = () => {};
  const closed = () => {
    offKeys();
    if (current?.token === token) current = undefined;
    if (!stepped) options.onClose?.();
  };
  const path = along ?? menu.path;
  // one step up (-1) or down (1) the path: the thing there's own menu, at the same point, along the same path
  const go = (d: -1 | 1, keyboard: boolean) => {
    const to = path && stepTarget(path, d);
    if (!path || !to) return;
    stepped = true;
    // its fields, not a spread: a path may be a class's (its methods on the prototype)
    const next: MenuPath<T> = {
      steps: path.steps,
      at: path.at + d,
      target: (s, i) => path.target(s, i),
      ...(path.levelLabel ? { levelLabel: (l: unknown) => path.levelLabel!(l) } : {}),
    };
    if (!openAt(menus, to, at, { ...options, keyboard, own: true }, next)) stepped = false;
  };
  // the ways that open a menu: a step whose thing has none (no route, no rows) is greyed, its key left alone
  const can = (d: -1 | 1) => {
    const to = path && stepTarget(path, d);
    return to !== undefined && !!menus.resolve(to, true);
  };
  const open = { [-1]: can(-1), 1: can(1) };
  const opts = {
    pointer: !options.keyboard,
    ...(menus.source ? { source: menus.source } : {}),
    ...(options.from ? { from: options.from } : {}),
    ...(options.root ? { root: options.root } : {}),
    onClose: closed,
    ...(menu.title ? { title: menu.title } : {}),
    ...(path
      ? {
          titleTools: () => [stepButton(menus, path, -1, open[-1], go), stepButton(menus, path, 1, open[1], go)],
        }
      : {}),
  };
  const close = openMenu(at, menu.rows, opts);
  // closed at once (what it is by is out of sight): no menu, no keys of one
  if (close.closed) return close;
  current = { token, close };
  options.onShow?.(target, close);
  if (path) {
    // Alt+↑ ↓ while it is open, before the menu's own arrows (the capture phase), only when it has a path
    const keys = (e: KeyboardEvent) => {
      if (!e.altKey || e.ctrlKey || e.metaKey || e.shiftKey || e.isComposing) return;
      if (e.key !== 'ArrowUp' && e.key !== 'ArrowDown') return;
      const d = e.key === 'ArrowUp' ? -1 : 1;
      if (!open[d]) return;
      e.preventDefault();
      e.stopPropagation();
      go(d, true);
    };
    document.addEventListener('keydown', keys, true);
    offKeys = () => document.removeEventListener('keydown', keys, true);
  }
  return close;
}

/** The keys that widen and narrow, as written once (shown per platform, `keyHint`). */
const StepKeys = { [-1]: 'Alt+↑', 1: 'Alt+↓' } as const;

/** The thing one step up (-1) or down (1) the path; none at its end. */
function stepTarget<T>(path: MenuPath<T>, d: -1 | 1): T | undefined {
  const i = path.at + d;
  const step = path.steps[i];
  return step ? path.target(step, i) : undefined;
}

/**
 * A title row's widen (-1) or narrow (1) button: named with the level it goes to and its key; at the path's end an
 * empty slot of its width (the title's words keep their place).
 */
function stepButton<T>(
  menus: ContextMenus<T>,
  path: MenuPath<T>,
  d: -1 | 1,
  live: boolean,
  go: (d: -1 | 1, keyboard: boolean) => void,
) {
  const step = path.steps[path.at + d];
  if (!step || !stepTarget(path, d)) {
    const slot = document.createElement('span');
    slot.className = classes.step;
    slot.setAttribute('aria-hidden', 'true');
    return slot;
  }
  const level = path.levelLabel ? path.levelLabel(step.level) : String(step.level);
  const key = keyHint(StepKeys[d]);
  const name = d < 0 ? menus.labels.widen(level, key) : menus.labels.narrow(level, key);
  const button = document.createElement('button');
  button.type = 'button';
  button.tabIndex = -1;
  button.className = classes.step;
  button.setAttribute('role', 'menuitem');
  button.dataset.step = d < 0 ? 'widen' : 'narrow';
  button.setAttribute('aria-label', name);
  button.setAttribute('aria-keyshortcuts', d < 0 ? 'Alt+ArrowUp' : 'Alt+ArrowDown');
  button.dataset.tip = name;
  if (!live) button.setAttribute('aria-disabled', 'true');
  button.addEventListener('click', (e) => {
    e.stopPropagation();
    if (live) go(d, e.detail === 0);
  });
  button.append(Glyph({ glyph: d < 0 ? lucideChevronUp : lucideChevronDown }));
  return button;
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
  /** The UI root the menus open in; default the one of the thing's anchor (popover §1). */
  readonly root?: HTMLElement;
}

/**
 * The routes to a thing's menu, delegated on a container (context-menu §3; one listener a list, not one a row):
 * `contextmenu` at the pointer; the menu key and Shift+F10 under `find`'s anchor; a press held `holdMs` within
 * `DragSlopPx` on touch or a pen (and, with `hold`, on a mouse), its ending click swallowed so it picks nothing. A right-drag
 * that moved past the slop opens nothing (it panned). `find` maps an event's target to the thing under it, none where
 * there is none. Called in a scope (its listeners are `on`'s); returns the uninstall.
 */
export function installMenuRoutes<T>(
  el: HTMLElement,
  menus: ContextMenus<T>,
  find: (from: EventTarget | null) => MenuFound<T> | undefined,
  options: MenuRoutesOptions = {},
): () => void {
  const open = (found: MenuFound<T>, at: MenuAt, more?: OpenRouteOptions) =>
    openRouteMenu(menus, found.target, at, {
      from: found.anchor,
      ...(options.root ? { root: options.root } : {}),
      ...more,
    });
  const holdMs = options.holdMs ?? HoldMs;
  let timer: unknown;
  let start = { x: 0, y: 0 };
  // the pointer holding: another one's press cancels the hold (two fingers are a pinch), its moves do not count
  let holder = -1;
  // this press opened the menu by its hold: its click and a touch's own `contextmenu` are the hold's
  let held = false;
  // a right press, and whether it moved past the slop (a pan: its `contextmenu` opens nothing)
  let right: { x: number; y: number } | undefined;
  let panned = false;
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
      // the browser's own long press (Android's, about 400 ms) or a Mac's ⌃-click came first: the hold opens nothing more
      // and its ending click picks nothing
      if (timer !== undefined) {
        stop();
        held = true;
        open(found, { x: e.clientX, y: e.clientY });
        return;
      }
      if (held || panned) return;
      open(found, { x: e.clientX, y: e.clientY });
    }),
    on<KeyboardEvent>(el, 'keydown', (e) => {
      if (e.defaultPrevented || e.isComposing) return;
      if (!isMenuKey(e)) return;
      const found = find(e.target);
      if (!found) return;
      e.preventDefault();
      // the menu takes the focus as it opens: the `contextmenu` the browser sends after the key is the menu's own
      open(found, { below: found.anchor }, { keyboard: true });
    }),
    on<PointerEvent>(el, 'pointerdown', (e) => {
      if (timer !== undefined && e.pointerId !== holder) return stop();
      stop();
      held = panned = false;
      right = e.button === 2 ? { x: e.clientX, y: e.clientY } : undefined;
      // a pen has no right button either: it holds as a finger does
      const touch = e.pointerType === 'touch' || e.pointerType === 'pen';
      if (!touch && !(options.hold && e.pointerType === 'mouse' && e.button === 0)) return;
      // a Mac's ⌃-press is its context menu's (selection §1); a press on a menu button (a row's ⋯) opens its own menu
      if (KeyPlatform.mac && e.ctrlKey) return;
      if ((e.target as Element | null)?.closest?.('[data-row-more], [aria-haspopup="menu"]')) return;
      const found = find(e.target);
      if (!found) return;
      start = { x: e.clientX, y: e.clientY };
      holder = e.pointerId;
      timer = DomHost.setTimeout(() => {
        timer = undefined;
        if (open(found, start)) held = true;
      }, holdMs);
    }),
    on<PointerEvent>(el, 'pointermove', (e) => {
      if (timer !== undefined && e.pointerId === holder && moved(e, start)) stop();
      if (right && !panned && moved(e, right)) panned = true;
    }),
    on<PointerEvent>(el, 'pointerup', (e) => e.pointerId === holder && stop()),
    on<PointerEvent>(el, 'pointercancel', (e) => e.pointerId === holder && stop()),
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
