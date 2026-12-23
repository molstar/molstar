/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type Child, createRoot, deepActiveElement, DomHost, on, onCleanup, rememberFocus } from '../../dom/index.js';
import type { ActionSource } from '../action/action.js';
import { dismissable } from '../popover/dismiss.js';
import { float, floatMount, themeOf } from '../popover/float.js';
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

/**
 * Where a menu opens: at a point of the window (client px: a pointer's); or by an element, tied to it (popover §1): under
 * it (a "…", its start edge on the element's), over it (a bar at the bottom of its stage), or beside it (a rail's button).
 */
export type MenuAt =
  | { readonly x: number; readonly y: number }
  | { readonly below: Element }
  | { readonly above: Element }
  | { readonly beside: Element; readonly side?: 'left' | 'right' };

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
 * the window where it is longer. By an element it follows it, marks it (`aria-expanded`) and closes with it. Closes on a
 * choice, on Escape or Tab, on a press elsewhere (dismiss.ts), as the window is resized and on a scroll that moves what
 * it opened from. Returns its close. The arrows move between its items (no Tab stops; a disabled one is reached, its
 * reason read); closed, the focus goes back to where it was. Its rows are list rows (styles §4, §5): an icon slot, kept
 * empty in a menu where some item has an icon, the label, the key. `options.title` is a title row above them (what the
 * menu is about); an item's `picture` (a data color's swatch, a view) takes its icon's slot. An item with `items` opens a
 * flyout beside its row, the menu staying open.
 */
export function openMenu(at: MenuAt, items: readonly MenuItem[], options: MenuOptions = {}): () => void {
  const by = 'below' in at ? at.below : 'above' in at ? at.above : 'beside' in at ? at.beside : undefined;
  // opened by a press on a menu button (`installMenuPress`): that button is its own, and a release on a row runs it
  const press = activePress;
  // a row a key opened it from is what it hangs from, not its button: a press on it is outside
  const button = by?.matches(OpensMenu) ? by : press?.anchor;
  const from = options.from ?? by ?? button;
  let closed = false;
  let dispose = () => {};
  const restore = rememberFocus();
  const own = options.root ? undefined : floatMount(from ?? document.body);
  const mount = options.root ?? own!.mount;
  // the theme of what it opens from, on each level (context-menu §5), as the dock's preview takes the canvas's
  // only where it differs from the theme where the menu is put: an attribute re-declares the theme's tokens, which
  // would drop a host's overrides on the UI root (its accent, its font) that the menu inherits
  const opener = themeOf(from);
  const theme = opener != null && opener !== themeOf(mount) ? opener : undefined;
  // its button says it is open while it is (`aria-expanded`: a menu button's state)
  button?.setAttribute('aria-expanded', 'true');
  const close = () => {
    if (closed) return;
    closed = true;
    if (button && openByAnchor.get(button) === close) openByAnchor.delete(button);
    button?.setAttribute('aria-expanded', 'false');
    // the focus in a flyout (a choice there, Tab) is lost with it: put back all the same
    const hadFocus = levels.contains(deepActiveElement(menu.ownerDocument) ?? null);
    levels.closeAll();
    // Its listeners go with its scope.
    dispose();
    restore(hadFocus ? menu.ownerDocument.body : menu);
    menu.remove();
    own?.end();
    options.onClose?.();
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
    dismissable({ layer: () => menu, root: mount, ...(button ? { anchor: button } : {}), tab: true, close });
    on(window, 'resize', close);
    // a scroll that moves what it is over; not its own rows', nor another panel's (a list that grows on its own)
    if (from) onScrolled(from, close);
    else on(window, 'scroll', (e) => !levels.contains(e.target as Node) && close(), { capture: true });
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
    if ('beside' in at) float(menu, { ...place, anchor: at.beside, side: at.side ?? 'left' });
    else if (by) float(menu, { ...place, anchor: by, side: 'above' in at ? 'above' : 'below' });
    else float(menu, { ...place, anchor: at as { x: number; y: number }, gap: 0 });
  });
  // The chosen one of a choice first, else the first usable; opened by the pointer, the menu itself (no row ringed).
  if (options.pointer) {
    menu.tabIndex = -1;
    menu.focus({ preventScroll: true });
  } else levels.focusStart();
  if (button) openByAnchor.set(button, close);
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

/** The open menus by the button they opened from: a press on it again closes its menu. */
const openByAnchor = new WeakMap<Element, () => void>();

/**
 * A menu button: one that says it opens a menu, and can be used now; not one with a press of its own (`data-own-press`:
 * a toolbar's, whose press holds for its menu and whose click runs its action).
 */
const MenuButton = 'button[aria-haspopup="menu"]:not(:disabled, [aria-disabled="true"], [data-own-press])';

/**
 * Menus open on the press (context-menu §3): in `root`, a pointer's press on a menu button (`aria-haspopup="menu"`: a
 * ⋯, a toolbar's menu) runs its click at once, the menu opening under the pointer still down; moved onto a row and
 * released there, the row runs (one gesture); released on the button, the menu stays. A press on the button of an open
 * menu closes it. The click after the press is the press's (not run again); a key's and a touch's clicks are as before.
 * Called in a scope (its listeners are `on`'s); returns the uninstall function.
 */
export function installMenuPress(root: HTMLElement): () => void {
  // this install: the press it starts carries it, so its cleanup forgets that press whatever was torn down first
  const owner = {};
  let eaten: Element | undefined;
  let release: unknown;
  const forget = () => {
    DomHost.clearTimeout(release);
    eaten = undefined;
    activePress = undefined;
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
        DomHost.clearTimeout(release);
        const open = openByAnchor.get(button);
        if (open) open();
        else {
          // kept until the press ends: a menu that opens a moment later (its items read first) is the press's too
          activePress = { x: e.clientX, y: e.clientY, anchor: button, owner };
          button.click();
        }
        // set after its own click ran: the click that ends the press is the one eaten
        eaten = button;
      },
      { capture: true },
    ),
    // the click that ends the press is the press's: eaten wherever it lands (a release on the button, or by the
    // common ancestor of the button and a row); a key's click (detail 0) never is
    on<MouseEvent>(
      root,
      'click',
      (e) => {
        if (!eaten || releasing || e.detail === 0) return;
        e.stopImmediatePropagation();
        e.preventDefault();
        eaten = undefined;
      },
      { capture: true },
    ),
    // the press ends: forgotten after its click (released outside the root: no click comes)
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
    DomHost.clearTimeout(release);
    if (activePress?.owner === owner) activePress = undefined;
  };
  onCleanup(end);
  return () => {
    for (const off of offs) off();
    end();
  };
}

/** The title row (what the menu is about) and its separator; with tools (a path's widen and narrow) at its end. */
function titleRow(title: string, tools: (() => Child) | undefined): () => Child {
  // the words a cut span of their own (whole in its tip), the tools after them
  return () => (
    <>
      <div class={classes.title} role="presentation">
        <span class={classes.titleText} title={title}>
          {title}
        </span>
        {tools?.()}
      </div>
      <div class={level.separator} role="separator" />
    </>
  );
}
