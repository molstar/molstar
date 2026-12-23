/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import {
  type Child,
  createRoot,
  DomHost,
  getScope,
  on,
  onCleanup,
  onRemoved,
  rememberFocus,
  runInScope,
} from '../../dom/index.js';
import type { ActionSource } from '../action/action.js';
import { dismissable } from '../popover/dismiss.js';
import { scaleOf } from '../popover/float.js';
import { classes as level } from './_generated/context-menu.module.css.js';
import { classes } from './_generated/title.module.css.js';
import { type MenuItem, menuLevels } from './menu-level.js';

export {
  AimStopMs,
  aimsAt,
  type MenuItem,
  type MenuPicture,
  flyoutSide,
  type MenuLevelOptions,
  type MenuLevels,
  menuLevels,
  submenuRows,
} from './menu-level.js';

/** How a menu behaves beyond its items. */
export interface ContextMenuOptions {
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
  /**
   * The button it opened from (`openMenuBeside`, `openMenuBelow` set it): a press on it is not outside (its click toggles
   * the menu: closing it on the press, then reopening on the click, kept it open).
   */
  readonly anchor?: Element;
  /**
   * The element it opens from (a row, a canvas, a bar's button): its theme (`closest('[data-msui-theme]')`) is the
   * menu's and its flyouts', so a menu opened from a dark part of a light page draws dark. Default: `anchor`; neither:
   * the theme of where it is put.
   */
  readonly from?: Element;
}
/** Where a menu goes: its corner (x, y), and where it goes instead when it would leave the window. */
interface MenuPlace {
  /** The menu's left edge, or its right edge with `alignEnd`. */
  readonly x: number;
  /** Its top. */
  readonly y: number;
  /** Its right edge at `x` (it opens to the left of `x`). */
  readonly alignEnd?: boolean;
  /** Its bottom here instead of its top at `y` where it would leave the window's bottom (default: `y`). */
  readonly bottom?: number;
  /** Its bottom at `bottom` first (it opens upward), its top at `y` only where it would leave the window's top. */
  readonly above?: boolean;
}

/**
 * Opens a menu at a point of the viewport (client px), in `root` (a UI root, so its tokens apply): below and to the
 * right of the point, flipped to the other side where it would leave the window (so near the bottom edge it opens
 * upward). It measures once, on opening. Closes on a choice, on Escape or Tab, on a press elsewhere (dismiss.ts) and when
 * the window resizes or scrolls; `close` ends it early. Returns that close. The arrows move between its items (no Tab
 * stops; a disabled one is reached, its reason read); closed, the focus goes back to where it was. Its rows are list rows (styles §4, §5): an icon slot, kept empty in a menu where some item has an
 * icon, the label, the key. `options.title` is a title row above them (what the menu is about); an item's
 * `picture` (a data color's swatch, a view) takes its icon's slot. An item with `items` opens a flyout beside its row, the menu staying open.
 */
export function openContextMenu(
  root: HTMLElement,
  at: { x: number; y: number },
  items: readonly MenuItem[],
  onClose?: () => void,
  options?: ContextMenuOptions,
): () => void {
  return openMenu(root, at, items, onClose, options);
}

/**
 * Opens a menu beside a button (a rail's, at a window's edge): on its `side`, its top at the button's top, or its bottom
 * at the button's bottom where it would leave the window (a button low on the rail opens upward); a unit clear of the
 * button. Otherwise as `openContextMenu`.
 */
export function openMenuBeside(
  root: HTMLElement,
  anchor: Element,
  items: readonly MenuItem[],
  side: 'left' | 'right' = 'left',
  onClose?: () => void,
  options?: ContextMenuOptions,
): () => void {
  const r = anchor.getBoundingClientRect();
  // A unit (styles §3) clear of the button.
  const gap = 4;
  return openMenu(
    root,
    side === 'left'
      ? { x: r.left - gap, y: r.top, alignEnd: true, bottom: r.bottom }
      : { x: r.right + gap, y: r.top, bottom: r.bottom },
    items,
    onClose,
    { ...options, anchor },
  );
}

/**
 * Opens a menu under a button inside its panel (a toolbar's filters): its start edge on the button's start edge (the
 * right edges in RTL), above the button where it would leave the window's bottom; flipped to the button's end edge where
 * it would leave the window's side. Otherwise as `openContextMenu`.
 */
export function openMenuBelow(
  root: HTMLElement,
  anchor: Element,
  items: readonly MenuItem[],
  onClose?: () => void,
  options?: ContextMenuOptions,
): () => void {
  return openAtAnchor(root, anchor, items, onClose, options, false);
}

/**
 * Opens a menu over a button inside its panel (a bar at the bottom of its stage: context-menu §3): as `openMenuBelow`,
 * but its bottom a unit above the button's top, below the button only where it would leave the window's top.
 */
export function openMenuAbove(
  root: HTMLElement,
  anchor: Element,
  items: readonly MenuItem[],
  onClose?: () => void,
  options?: ContextMenuOptions,
): () => void {
  return openAtAnchor(root, anchor, items, onClose, options, true);
}

function openAtAnchor(
  root: HTMLElement,
  anchor: Element,
  items: readonly MenuItem[],
  onClose: (() => void) | undefined,
  options: ContextMenuOptions | undefined,
  above: boolean,
): () => void {
  const r = anchor.getBoundingClientRect();
  const rtl = getComputedStyle(anchor).direction === 'rtl';
  // A unit (styles §3) clear of the button.
  const gap = 4;
  const at = rtl
    ? { x: r.right, y: r.bottom + gap, alignEnd: true, bottom: r.top - gap, above }
    : { x: r.left, y: r.bottom + gap, bottom: r.top - gap, above };
  return openMenu(root, at, items, onClose, { ...options, anchor });
}

function openMenu(
  root: HTMLElement,
  at: MenuPlace,
  items: readonly MenuItem[],
  onClose?: () => void,
  options: ContextMenuOptions = {},
): () => void {
  // opened by a press on a menu button (`installMenuPress`): that button is its anchor, and a release on a row runs it
  const press = activePress;
  if (press && !options.anchor) options = { ...options, anchor: press.anchor };
  let closed = false;
  let dispose = () => {};
  const restore = rememberFocus();
  // where its levels go: `root`, or a wrapper outside the ancestor that would make its `fixed` offset (`mountFor`)
  const { mount, unmount, scale } = mountFor(root);
  // the theme of what it opens from, on each level (context-menu §5), as the dock's preview takes the canvas's
  // only where it differs from the theme where the menu is put: an attribute re-declares the theme's tokens, which
  // would drop a host's overrides on the UI root (its accent, its font) that the menu inherits
  const themeOf = (el: Element | undefined) => el?.closest('[data-msui-theme]')?.getAttribute('data-msui-theme');
  const opener = themeOf(options.from ?? options.anchor);
  const theme = opener != null && opener !== themeOf(mount) ? opener : undefined;
  // its button says it is open while it is (`aria-expanded` on the anchor: a menu button's state)
  options.anchor?.setAttribute('aria-expanded', 'true');
  const close = () => {
    if (closed) return;
    closed = true;
    if (options.anchor && openByAnchor.get(options.anchor) === close) openByAnchor.delete(options.anchor);
    options.anchor?.setAttribute('aria-expanded', 'false');
    // the focus in a flyout (a choice there, Tab) is lost with it: put back all the same
    const hadFocus = levels.contains(menu.ownerDocument.activeElement);
    levels.closeAll();
    // Its listeners go with its scope.
    dispose();
    restore(hadFocus ? menu.ownerDocument.body : menu);
    menu.remove();
    unmount();
    onClose?.();
  };

  let levels!: ReturnType<typeof menuLevels>;
  let menu!: HTMLElement;
  let scope!: ReturnType<typeof getScope>;
  createRoot((d) => {
    dispose = d;
    scope = getScope();
    levels = menuLevels(items, {
      ...(options.source ? { source: options.source } : {}),
      swatch: classes.swatch,
      ...(options.title ? { header: titleRow(options.title, options.titleTools), label: options.title } : {}),
      restMs: options.restMs,
      onSubmenuClose: options.onSubmenuClose,
      theme,
      mount: () => mount,
      scale,
      close,
    });
    menu = levels.el;
    // In the menu's own scope (dom §6): removed when it closes. The shared Escape rule in the UI it was opened in
    // (`root`: Escape in another UI root on the page is not its); Tab closes it, the focus back where it was (and on
    // from there). Its flyouts are layers opened after it: a press in one is not outside.
    dismissable({
      layer: () => menu,
      root,
      ...(options.anchor ? { anchor: options.anchor } : {}),
      tab: true,
      close,
    });
    on(window, 'resize', close);
    on(window, 'scroll', close, { capture: true });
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
  });
  mount.append(menu);
  // The UI it was opened in goes while it is open (a viewer closed, its page's view changed): it goes too, and its
  // listeners on the page with it; its mount emptied under it, the same.
  runInScope(scope, () => {
    onRemoved(root, close);
    onRemoved(menu, close);
  });
  // Measured once, now: the flip at the window's edges. Under a scaled root (`mountFor`) in the wrapper's frame: the
  // point and the window divided by the scale, the menu's own sizes as laid out.
  const w = menu.offsetWidth;
  const h = menu.offsetHeight;
  const ax = at.x / scale;
  const ay = at.y / scale;
  const abottom = at.bottom === undefined ? undefined : at.bottom / scale;
  const winW = window.innerWidth / scale;
  const winH = window.innerHeight / scale;
  const left = at.alignEnd ? ax - w : ax;
  const x = at.alignEnd
    ? left < 4
      ? Math.min(winW - w - 4, ax)
      : left
    : left + w > winW - 4
      ? Math.max(4, ax - w)
      : left;
  const y = at.above
    ? (abottom ?? ay) - h < 4
      ? Math.max(4, Math.min(ay, winH - 4 - h))
      : (abottom ?? ay) - h
    : ay + h > winH - 4
      ? Math.max(4, (abottom ?? ay) - h)
      : ay;
  menu.style.transform = `translate(${Math.round(x)}px, ${Math.round(y)}px)`;
  // The chosen one of a choice first, else the first usable; opened by the pointer, the menu itself (no row ringed).
  if (options.pointer) {
    menu.tabIndex = -1;
    menu.focus({ preventScroll: true });
  } else levels.focusStart();
  if (options.anchor) openByAnchor.set(options.anchor, close);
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

/** Whether `el` makes a containing block for a `position: fixed` descendant (it then places against `el`, not the viewport). */
function containsFixed(el: Element): boolean {
  const cs = el.ownerDocument.defaultView?.getComputedStyle(el);
  const inline = (el as HTMLElement).style;
  // the computed value, else the inline one (an environment that computes few properties)
  const get = (name: string) => cs?.getPropertyValue(name) || inline?.getPropertyValue(name) || '';
  const set = (v: string) => v !== '' && v !== 'none';
  return (
    set(get('transform')) ||
    set(get('scale')) ||
    set(get('translate')) ||
    set(get('rotate')) ||
    set(get('filter')) ||
    set(get('perspective')) ||
    set(get('backdrop-filter')) ||
    /paint|layout|strict|content/.test(get('contain')) ||
    /transform|filter|perspective|contain/.test(get('will-change'))
  );
}

/**
 * Where a menu's levels are put. A menu is `position: fixed` and placed in viewport coordinates, which is wrong inside
 * an ancestor with a `transform`, `filter`, `contain` or `will-change` (that ancestor becomes its containing block): so
 * then a wrapper takes it, in the document's body (the shadow root a UI root is in), carrying the nearest UI root's class,
 * theme and inline tokens so its styles still apply. Otherwise it is put in `root` itself.
 */
function mountFor(root: HTMLElement): { mount: HTMLElement; unmount: () => void; scale: number } {
  let skewed = false;
  for (let el: Element | null = root; el && !skewed; el = el.parentElement) skewed = containsFixed(el);
  if (!skewed) return { mount: root, unmount() {}, scale: 1 };
  const doc = root.ownerDocument;
  const wrap = doc.createElement('div');
  const scale = scaleOf(root);
  if (scale === 1) wrap.style.display = 'contents';
  else {
    // A root shown scaled (styles §10, Menus under a scaled root): the wrapper is a box at the window's corner, scaled by the root's scale
    // about it, so the levels in it are as big as the root around them. The placing is in its frame (the points and
    // the window over `scale`).
    wrap.style.cssText = `display:block;position:fixed;inset:0 auto auto 0;width:0;height:0;margin:0;padding:0;transform:scale(${scale});transform-origin:0 0;z-index:var(--msui-z-overlay);`;
    wrap.dataset.msuiScale = String(scale);
  }
  const ui = root.closest<HTMLElement>('.msui-root');
  const theme = root.closest<HTMLElement>('[data-msui-theme]');
  if (ui) {
    wrap.className = ui.className;
    // the host's token overrides on the root (custom properties inherit to the menu): only those, never its position,
    // size or transform, which are the root's own
    for (let i = 0; i < ui.style.length; i++) {
      const name = ui.style[i];
      if (name.startsWith('--')) wrap.style.setProperty(name, ui.style.getPropertyValue(name));
    }
  } else wrap.classList.add('msui-root');
  if (theme) wrap.setAttribute('data-msui-theme', theme.getAttribute('data-msui-theme') ?? '');
  const node = root.getRootNode();
  (typeof ShadowRoot !== 'undefined' && node instanceof ShadowRoot ? node : doc.body).append(wrap);
  return { mount: wrap, unmount: () => wrap.remove(), scale };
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
