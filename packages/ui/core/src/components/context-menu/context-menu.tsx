/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import {
  type Child,
  createRoot,
  deepActiveElement,
  DomHost,
  frame,
  isInside,
  on,
  onCleanup,
  rememberFocus,
} from '../../dom/index.js';
import type { ActionSource } from '../action/action.js';
import { writeCutText } from '../cut-text/cut.js';
import { dismissable } from '../popover/dismiss.js';
import { float, floatMount, outOfSight, themeOf } from '../popover/float.js';
import { onScrolled } from '../popover/follow.js';
import { classes as level } from './_generated/context-menu.module.css.js';
import { classes } from './_generated/title.module.css.js';
import { type MenuItem, menuLevels } from './menu-level.js';

export {
  AimStopMs,
  aimsAt,
  type MenuItem,
  type MenuPicture,
  type MenuLevelOptions,
  type MenuLevels,
  menuLevels,
  submenuRows,
} from './menu-level.js';

/** What a menu is by: an element, or a function that finds it again where it may be drawn anew (popover §1). */
export type MenuBy = Element | (() => Element | undefined);

/**
 * Where a menu opens: at a point of the window (client px: a pointer's); or by an element, tied to it (popover §1): under
 * it (a "…", its start edge on the element's), over it (a bar at the bottom of its stage), or beside it (a rail's button).
 */
export type MenuAt =
  | { readonly x: number; readonly y: number }
  | { readonly below: MenuBy }
  | { readonly above: MenuBy }
  | { readonly beside: MenuBy; readonly side?: 'left' | 'right' };

/** A menu's close: called again it does nothing. `closed`: it closed, however; at once where it had nothing to be by. */
export interface MenuClose {
  (): void;
  readonly closed: boolean;
}

/** How a menu behaves beyond its items. */
export interface MenuOptions {
  /**
   * The element a menu at a point opens from (a row, a canvas): its UI root and its theme are the menu's
   * (context-menu §5), and a scroll that moves it closes the menu. By an element: that element.
   */
  readonly from?: Element;
  /** The UI root it is put in (default: the one of what it opens from, popover §1). */
  readonly root?: HTMLElement;
  /** It closed, however. */
  readonly onClose?: () => void;
  /** Reads the rows that name a command (action §2): the app's command manager. */
  readonly source?: ActionSource;
  /**
   * The menu's title row (a picked item's menu: what was clicked, "Item 12 | A"): above the items, muted, no item (the arrows
   * skip it), cut with an ellipsis past the menu's width, a separator under it; the menu is labelled by it.
   */
  readonly title?: string;
  /**
   * Controls at the title row's end (a path's widen and narrow: `openRouteMenu`, context-menu §3): menu items marked
   * `data-step`, reached by the arrows above the rows, never the row a level opens on.
   */
  readonly titleTools?: () => Child;
  /** Opened by the pointer: the menu itself takes the focus and no row is ringed; ↓ goes to its first row. */
  readonly pointer?: boolean;
  /**
   * How long the pointer rests on a submenu's row before its flyout opens (with no flyout open); default 300 ms. 0 turns
   * resting off: a click or a key opens a flyout, and it stays until another opens or it is closed. With a flyout open,
   * another row of its level switches at once, unless the pointer heads into the flyout (menu aim, `aimsAt`: inside the
   * area spanned by where it was and the flyout's four corners): the flyout then stays, and the switch waits until the
   * pointer stops (`AimStopMs`) or turns away. Why: a diagonal move into a flyout crosses the rows between.
   */
  readonly restMs?: number;
  /** A flyout closed alone (← or Escape, or the rest on another row), the menu still open. */
  readonly onSubmenuClose?: () => void;
}

/** What is marked open while its menu is, and closes it by a press of its own: a button. */
const OpensMenu = 'button:not([role]), [role="button"], [aria-haspopup]';

/** A unit (styles §3) clear of what it opens by. */
const MenuGap = 4;

/**
 * Opens a menu (context-menu, popover §1): at a point it opens below and to the right of it, by an element where `at`
 * says, on the other side where it would leave the window; put in the UI root of what it opens from, scrolling inside
 * the window where it is longer. By an element it follows it, marks it (`aria-expanded`) and closes with it; one element
 * has one menu, and a press on it closes that and opens none (context-menu §3). Closes on a choice, on Escape or Tab, on
 * a press elsewhere (dismiss.ts), as the window is resized and on a scroll that moves what it opened from. Returns its
 * close. The arrows move between its items (no Tab stops; a disabled one is reached, its reason read); closed, the focus
 * goes back to where it was. Its rows are list rows (styles §4, §5): an icon slot, kept empty in a menu where some item
 * has an icon, the label, the key. `options.title` is a title row above them (what the menu is about); an item's
 * `picture` (a data color's swatch, a view) takes its icon's slot. An item with `items` opens a flyout beside its row,
 * the menu staying open.
 */
export function openMenu(at: MenuAt, items: readonly MenuItem[], options: MenuOptions = {}): MenuClose {
  const given = 'below' in at ? at.below : 'above' in at ? at.above : 'beside' in at ? at.beside : undefined;
  const by = typeof given === 'function' ? given() : given;
  let closed = false;
  // nothing to be by, or it left the document before its rows came: no menu, never one in the window's corner
  if (given ? !by?.isConnected : options.from && !options.from.isConnected) {
    options.onClose?.();
    return Object.defineProperty(() => {}, 'closed', { value: true }) as unknown as MenuClose;
  }
  // opened by a press on a menu button (`installMenuPress`): that button is its own, and a release on a row runs it
  const press = activePress;
  // a row a key opened it from is what it hangs from, not its button: a press on it is outside
  let button = by?.matches(OpensMenu) ? by : press?.anchor;
  if (button) openBy.get(button)?.();
  const owns = !!button && button === by;
  let from = options.from?.isConnected ? options.from : (by ?? options.from ?? button);
  // asked for by a key from a button scrolled away: the button is brought back, else the menu would go at once
  const arrives = !!by && outOfSight(by);
  if (arrives) by.scrollIntoView?.({ block: 'nearest', inline: 'nearest', behavior: 'instant' });
  let dispose = () => {};
  const restore = rememberFocus(() => button as HTMLElement | undefined);
  const own = options.root ? undefined : floatMount(from ?? document.body);
  const mount = options.root ?? own!.mount;
  // the theme of what it opens from, on each level (context-menu §5), as the dock's preview takes the canvas's
  // only where it differs from the theme where the menu is put: an attribute re-declares the theme's tokens, which
  // would drop a host's overrides on the UI root (its accent, its font) that the menu inherits
  const opener = themeOf(from);
  const theme = opener != null && opener !== themeOf(mount) ? opener : undefined;
  const close = Object.defineProperty(
    () => {
      if (closed) return;
      closed = true;
      unmark();
      // the focus in a flyout (a choice there, Tab) is lost with it: put back all the same
      const hadFocus = levels.contains(deepActiveElement(menu.ownerDocument) ?? null);
      levels.closeAll();
      // Its listeners go with its scope.
      dispose();
      restore(hadFocus ? menu.ownerDocument.body : menu);
      menu.remove();
      own?.end();
      options.onClose?.();
    },
    'closed',
    { get: () => closed },
  ) as unknown as MenuClose;
  // its button says it is open while it is (`aria-expanded`), then what it said before, unless that changed meanwhile
  let said: string | null = null;
  const mark = () => {
    if (!button) return;
    openBy.set(button, close);
    said = button.getAttribute('aria-expanded');
    button.setAttribute('aria-expanded', 'true');
  };
  const unmark = () => {
    if (!button || openBy.get(button) !== close) return;
    openBy.delete(button);
    if (button.getAttribute('aria-expanded') !== 'true') return;
    if (said === null) button.removeAttribute('aria-expanded');
    else button.setAttribute('aria-expanded', said);
  };
  mark();
  /** What it is by, found again where it was drawn anew: marked in its place. */
  const again = () => {
    const now = (given as () => Element | undefined)();
    if (now?.isConnected && owns && now !== button) {
      unmark();
      button = now;
      mark();
    }
    if (now && !from?.isConnected) from = now;
    return now;
  };

  let levels!: ReturnType<typeof menuLevels>;
  let menu!: HTMLElement;
  createRoot((d) => {
    dispose = d;
    levels = menuLevels(items, {
      ...(options.source ? { source: options.source } : {}),
      swatch: classes.swatch,
      ...(options.title ? { header: titleRow(options.title, options.titleTools), label: options.title } : {}),
      restMs: options.restMs,
      onSubmenuClose: options.onSubmenuClose,
      theme,
      mount: () => mount,
      close,
    });
    menu = levels.el;
    // In the menu's own scope (dom §6): removed when it closes. The shared Escape rule in the UI it was opened in
    // (`root`: Escape in another UI root on the page is not its); Tab closes it, the focus back where it was (and on
    // from there). Its flyouts are layers opened after it: a press in one is not outside.
    dismissable({ layer: () => menu, root: mount, anchor: () => button, tab: true, close });
    // with its element taken away it is no longer open: the press is the button's
    if (button) ownPresses(() => (menu.isConnected ? button : undefined), close);
    on(window, 'resize', close);
    // a scroll that moves what it is over; not its own rows', nor another panel's (a list that grows on its own)
    if (from) {
      // its button's own scroll into view, told in the next frame, is none
      let arriving = arrives;
      if (arriving)
        frame(() => {
          arriving = false;
        });
      onScrolled(
        from,
        () => !arriving && close(),
        () => from!,
      );
    } else on(window, 'scroll', (e) => !levels.contains(e.target as Node) && close(), { capture: true });
    // Drag-release: opened by a press, the release over a row (the pointer moved off the button) runs it, as a click.
    if (press)
      on<PointerEvent>(
        window,
        'pointerup',
        (e) => {
          const moved = Math.hypot(e.clientX - press.x, e.clientY - press.y) > DragSlopPx;
          const row = (e.target as Element | null)?.closest?.<HTMLElement>('[role^="menuitem"]');
          if (!closed && moved && row && levels.contains(row)) {
            // the row's own click, not the press's (which `installMenuPress` eats)
            releasing = true;
            try {
              row.click();
            } finally {
              releasing = false;
            }
          }
        },
        { once: true },
      );
    mount.append(menu);
    // Its button, or the UI it was opened in, goes while it is open (a row removed, a viewer closed, its page's view
    // changed): it goes too, and its listeners on the page with it.
    const place = { gap: MenuGap, root: mount, away: close, gone: close };
    const anchor = typeof given === 'function' ? again : by;
    if (anchor) {
      const side = 'beside' in at ? (at.side ?? 'left') : 'above' in at ? 'above' : 'below';
      float(menu, { ...place, anchor, side });
    } else float(menu, { ...place, anchor: at as { x: number; y: number }, gap: 0 });
  });
  if (closed) return close;
  // The chosen one of a choice first, else the first usable; opened by the pointer, the menu itself (no row ringed).
  if (options.pointer) {
    menu.tabIndex = -1;
    menu.focus({ preventScroll: true });
  } else levels.focusStart();
  return close;
}

/**
 * How far the pointer moves from its press before a release over a row runs it (px): a still click does not. A held
 * press that moves past it is a drag, not a hold (`installMenuRoutes`).
 */
export const DragSlopPx = 4;

/** The press opening a menu now (`installMenuPress`): where it was, and its button. */
let activePress:
  | { readonly x: number; readonly y: number; readonly anchor: HTMLElement; readonly owner: object }
  | undefined;

/** A press on a menu button is opening its menu now (`installMenuPress`): its click is the pointer's, not a key's. */
export function menuPressActive(): boolean {
  return activePress !== undefined;
}

/** A release over a row is running it (its click is the row's). */
let releasing = false;

/** The open menus by what they opened from: it has one. */
const openBy = new WeakMap<Element, MenuClose>();

/**
 * How long after its release a touch's or a pen's click may come (ms). A mouse's comes with the release; theirs in a later
 * task, once the browser knows that it was a tap.
 */
const TapClickMs = 500;

/** The press whose click runs nothing: it opened a menu, or closed the one of what it is on. */
let spent: { readonly on: Element; end(): void } | undefined;

/** Takes the click that ends the press on `el`, wherever it lands; a key's (detail 0) never. */
function eatClick(el: Element): void {
  spent?.end();
  const off = new AbortController();
  let release: unknown;
  const mine = {
    on: el,
    end() {
      DomHost.clearTimeout(release);
      off.abort();
      if (spent === mine) spent = undefined;
    },
  };
  spent = mine;
  const hear = <E extends Event>(type: string, fn: (e: E) => void) =>
    window.addEventListener(type, fn as (e: Event) => void, { capture: true, signal: off.signal });
  hear<MouseEvent>('click', (e) => {
    if (releasing || e.detail === 0) return;
    e.stopImmediatePropagation();
    e.preventDefault();
    mine.end();
  });
  // no click comes: released elsewhere, cancelled (a scroll), or lost to another window; the next press is another's
  hear<PointerEvent>('pointerup', (e) => {
    DomHost.clearTimeout(release);
    release = DomHost.setTimeout(mine.end, e.pointerType === 'mouse' ? 0 : TapClickMs);
  });
  for (const type of ['pointerdown', 'pointercancel']) hear(type, mine.end);
  // the window's own, not a blur in it
  window.addEventListener('blur', mine.end, { signal: off.signal });
}

/**
 * In an open menu's scope: a press on what it opened from closes it, its click run by nobody, so the same press never
 * opens it again; a click with no press there (a screen reader's) does the same. A right press closes it as one elsewhere
 * does: its `contextmenu` opens what it opens.
 */
function ownPresses(button: () => Element | undefined, close: () => void): void {
  on<PointerEvent>(
    window,
    'pointerdown',
    (e) => {
      const el = button();
      if (!el || !isInside(e, el)) return;
      close();
      if (e.button === 0) eatClick(el);
    },
    { capture: true },
  );
  on<MouseEvent>(
    window,
    'click',
    (e) => {
      // the click of the press that opened it is that press's
      if (releasing || (spent && e.detail > 0) || !isInside(e, button())) return;
      e.stopImmediatePropagation();
      e.preventDefault();
      close();
    },
    { capture: true },
  );
}

/**
 * A menu button: one that says it opens a menu, and can be used now; not one with a press of its own (`data-own-press`:
 * a toolbar's, whose press holds for its menu and whose click runs its action).
 */
const MenuButton = 'button[aria-haspopup="menu"]:not(:disabled, [aria-disabled="true"], [data-own-press])';

/**
 * Menus open on the press (context-menu §3): in `root`, a mouse's or a pen's press on a menu button
 * (`aria-haspopup="menu"`: a ⋯, a toolbar's menu) runs its click at once, the menu opening under the pointer still down;
 * moved onto a row and released there, the row runs (one gesture); released on the button, the menu stays. The click
 * after the press is the press's (not run again); a key's and a touch's clicks are as before. That a press on the button
 * of an open menu closes it is the menu's own (`openMenu`). Called in a scope (its listeners are `on`'s); returns the
 * uninstall function.
 */
export function installMenuPress(root: HTMLElement): () => void {
  // this install: the press it starts carries it, so its cleanup forgets that press whatever was torn down first
  const owner = {};
  let release: unknown;
  const forget = () => {
    DomHost.clearTimeout(release);
    if (activePress?.owner === owner) activePress = undefined;
  };
  const offs = [
    on<PointerEvent>(
      root,
      'pointerdown',
      (e) => {
        if (e.button !== 0 || e.pointerType === 'touch') return;
        const button = (e.target as Element | null)?.closest?.<HTMLElement>(MenuButton);
        if (!button || !root.contains(button)) return;
        e.preventDefault();
        // this press closed its menu
        if (spent?.on === button) return;
        DomHost.clearTimeout(release);
        // kept until the press ends: a menu that opens a moment later (its items read first) is the press's too
        activePress = { x: e.clientX, y: e.clientY, anchor: button, owner };
        button.click();
        // set after its own click ran: the click that ends the press is the one eaten (a release on the button, or by
        // the common ancestor of the button and a row)
        eatClick(button);
      },
      { capture: true },
    ),
    // the press ends: what opens after is not its own (its click, when it comes, is `eatClick`'s)
    on(window, 'pointerup', () => {
      DomHost.clearTimeout(release);
      release = DomHost.setTimeout(forget, 0);
    }),
    // a press that never ends in a release here (cancelled, lost to a frame or another window): forgotten now
    on(window, 'pointercancel', forget),
    on(window, 'blur', forget),
  ];
  // a press it started ends with it, its scope's end or its uninstall (no release will come to forget it): the press is
  // module state, and a later key's click elsewhere read as the pointer's (its menu opened with no row ringed)
  const end = () => {
    if (activePress?.owner === owner && spent?.on === activePress.anchor) spent.end();
    forget();
  };
  onCleanup(end);
  return () => {
    for (const off of offs) off();
    end();
  };
}

/** The title row (what the menu is about) and its separator; with tools (a path's widen and narrow) at its end. */
function titleRow(title: string, tools: (() => Child) | undefined): () => Child {
  // the words a cut text of their own (whole in its tip), the tools after them
  return () => (
    <>
      <div class={classes.title} role="presentation">
        <span class={classes.titleText} data-tip-overflow="" ref={(el: HTMLElement) => writeCutText(el, title)} />
        {tools?.()}
      </div>
      <div class={level.separator} role="separator" />
    </>
  );
}
