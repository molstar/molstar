/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { pointInPolygon2D } from '@molstar/core/math/geometry/polygon';
import { type Child, createRoot, DomHost, isInside, menuItems, menuKeys, on, rememberFocus } from '../../dom/index.js';
import { keyHint } from '../../commands/keys.js';
import { Icon, type IconRef } from '../icon/icon.js';
import { dismissable } from '../popover/dismiss.js';
import { classes } from './_generated/context-menu.module.css.js';

/** One entry: what it is called, what it does; an icon is optional. */
export interface ContextMenuItem {
  id: string;
  label: string;
  icon?: IconRef;
  /** Why it cannot be used now: greyed, not run, the reason in its tooltip and its description (still focusable). */
  disabled?: string;
  /**
   * Its picture in the icon's slot, in place of an icon: a data color as a swatch (`{ color }`, a CSS color: a theme's
   * or a layer's), or a small view of its own (a type's glyph). A menu with a picture keeps the slot for every row.
   */
  picture?: ContextMenuPicture;
  /** Its key, as text (`⌘K`, or `mod+K`, `Alt+↑`: shown per platform, `keyHint`), quiet at the row's end. */
  shortcut?: string;
  /**
   * One of a single choice (`menuitemradio`): the chosen one (true) in the accent with a check at the row's end. Set on
   * every item of the choice.
   */
  checked?: boolean;
  /**
   * An on-off row (`menuitemcheckbox`): `checked` its state, a check at the row's end when on, not the accent (a choice's
   * mark); not focused first as a choice's chosen row is.
   */
  toggle?: boolean;
  run(): void;
  /** It starts a group of its own: a separator above it (a menu's "Show all" and "Hide all" after its choices). */
  separated?: boolean;
  /**
   * A submenu: a flyout beside this row (right of it, left of the menu where there is no room), the menu staying open
   * and the row `aria-expanded`. A click, →, Enter, Space or the pointer resting on the row (`restMs`) opens it; ← or
   * Escape in it closes it alone (the focus back on the row), a choice in it closes the whole menu. `run` is not called
   * for such a row.
   */
  items?: readonly ContextMenuItem[];
  /**
   * The row took the focus or the pointer (a preview of its choice): each time, in the flyouts too. A function it returns
   * ends the preview: called when another row takes the focus or the pointer (a greyed one too), and when the menu closes
   * (a choice, Escape, a press outside), before a choice's `run`.
   */
  onActive?(): void | (() => void);
}

/** A row's picture: a data color's swatch, or a view of its own. */
export type ContextMenuPicture = { readonly color: string } | (() => Child);

/** How a menu behaves beyond its items. */
export interface ContextMenuOptions {
  /**
   * The menu's title row (the atom menu's: what was clicked, "ALA 12 | A"): above the items, muted, no item (the arrows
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

/** The default rest, ms. */
const DefaultRestMs = 300;

/** How long the pointer stays still, while it aims at a flyout over another row, before that row takes over (ms). */
export const AimStopMs = 100;

/** A point of the viewport (client px). */
interface Point {
  readonly x: number;
  readonly y: number;
}

/**
 * Whether a move from `from` to `to` heads into `flyout` (menu aim, context-menu §2): `to` lies inside the area spanned
 * by `from` and the flyout's four corners (their convex hull), the flyout widened a little above and below so a move
 * along its edge counts. The four corners, not only the near two: a flyout reaching above or below its row (moved to
 * stay in the window) is aimed at by a move toward its far side too. A still pointer aims at nothing.
 */
export function aimsAt(from: Point, to: Point, flyout: { left: number; right: number; top: number; bottom: number }) {
  if (from.x === to.x && from.y === to.y) return false;
  const slack = 8;
  const top = flyout.top - slack;
  const bottom = flyout.bottom + slack;
  if (to.x >= flyout.left && to.x <= flyout.right && to.y >= top && to.y <= bottom) return true;
  // The hull of a point and a box is the box and the triangles from the point to each of the box's edges.
  const corners: [number, number][] = [
    [flyout.left, top],
    [flyout.right, top],
    [flyout.right, bottom],
    [flyout.left, bottom],
  ];
  for (let i = 0; i < 4; i++) {
    if (pointInPolygon2D(to.x, to.y, [[from.x, from.y], corners[i], corners[(i + 1) % 4]])) return true;
  }
  return false;
}

/**
 * Where a flyout of width `w` goes beside its parent menu `p` in a window `windowWidth` wide (context-menu §2): to the
 * right unless it would leave the window, then to the left; never over the parent. Where neither side holds it whole,
 * on the roomier one, `width` the room there (the flyout narrowed to it).
 */
export function flyoutSide(
  p: { readonly left: number; readonly right: number },
  w: number,
  windowWidth: number,
): { x: number; width?: number } {
  // a hair clear of the parent, 4 px clear of the window's edges (styles §3's unit)
  const gap = 2;
  const edge = 4;
  const right = p.right + gap;
  const roomRight = windowWidth - edge - right;
  const roomLeft = p.left - gap - edge;
  if (w <= roomRight) return { x: right };
  if (w <= roomLeft) return { x: p.left - gap - w };
  if (roomRight >= roomLeft) return { x: right, width: Math.max(0, roomRight) };
  return { x: edge, width: Math.max(0, roomLeft) };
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
 * icon, the label, the shortcut. `options.title` is a title row above them (what the menu is about); an item's
 * `picture` (a data color's swatch, a view) takes its icon's slot. An item with `items` opens a flyout beside its row, the menu staying open.
 */
export function openContextMenu(
  root: HTMLElement,
  at: { x: number; y: number },
  items: readonly ContextMenuItem[],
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
  items: readonly ContextMenuItem[],
  side: 'left' | 'right' = 'left',
  onClose?: () => void,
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
    { anchor },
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
  items: readonly ContextMenuItem[],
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
  items: readonly ContextMenuItem[],
  onClose?: () => void,
  options?: ContextMenuOptions,
): () => void {
  return openAtAnchor(root, anchor, items, onClose, options, true);
}

function openAtAnchor(
  root: HTMLElement,
  anchor: Element,
  items: readonly ContextMenuItem[],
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

/** An open flyout: its element, the row it opened from, the menu level that row is in. */
interface Flyout {
  readonly el: HTMLElement;
  readonly row: HTMLElement;
  readonly dispose: () => void;
}

/** Ids for the flyouts and their rows. */
let flyoutIds = 0;

/** A level's first usable row, else its first (the title row's tools are no rows to open on). */
const firstRow = (el: HTMLElement) =>
  el.querySelector<HTMLElement>('[role^="menuitem"]:not([aria-disabled="true"], [data-step])') ??
  el.querySelector<HTMLElement>('[role^="menuitem"]:not([data-step])');

/** Whether a level holds a choice with a chosen row that can be picked (a toggle on is none). */
const hasChoice = (items: readonly ContextMenuItem[]) =>
  items.some((i) => i.checked === true && !i.toggle && !i.disabled);

/** Where a level opens (context-menu §1): the chosen one of a choice, else its first usable row (a toggle on is none). */
const startRow = (el: HTMLElement) =>
  el.querySelector<HTMLElement>('[role="menuitemradio"][aria-checked="true"]:not([aria-disabled="true"])') ??
  firstRow(el);

function openMenu(
  root: HTMLElement,
  at: MenuPlace,
  items: readonly ContextMenuItem[],
  onClose?: () => void,
  options: ContextMenuOptions = {},
): () => void {
  // opened by a press on a menu button (`installMenuPress`): that button is its anchor, and a release on a row runs it
  const press = activePress;
  if (press && !options.anchor) options = { ...options, anchor: press.anchor };
  let closed = false;
  let dispose = () => {};
  const restMs = options.restMs ?? DefaultRestMs;
  const restore = rememberFocus();
  // where its levels go: `root`, or a wrapper outside the ancestor that would make its `fixed` offset (`mountFor`)
  const { mount, unmount } = mountFor(root);
  // the theme of what it opens from, on each level (context-menu §5), as the dock's preview takes the canvas's
  // only where it differs from the theme where the menu is put: an attribute re-declares the theme's tokens, which
  // would drop a host's overrides on the UI root (its accent, its font) that the menu inherits
  const themeOf = (el: Element | undefined) => el?.closest('[data-msui-theme]')?.getAttribute('data-msui-theme');
  const opener = themeOf(options.from ?? options.anchor);
  const theme = opener != null && opener !== themeOf(mount) ? opener : undefined;
  // The open flyouts: `flyouts[d]` hangs from a row of level `d` (the menu is level 0).
  const flyouts: Flyout[] = [];
  let timer: unknown;
  let timerRow: HTMLElement | undefined;
  // The pointer's last places, the latest first (menu aim: where it came from).
  const pointer: Point[] = [];
  const stopTimer = () => {
    if (timer !== undefined) DomHost.clearTimeout(timer);
    timer = timerRow = undefined;
  };
  /** Closes the flyouts of levels `from` and deeper, the innermost first. */
  const closeFlyouts = (from: number, tell = true) => {
    const was = flyouts.length;
    // the preview of a row in a level that closes ends with it
    if (activeDepth > from) endActive();
    while (flyouts.length > from) {
      const f = flyouts.pop()!;
      f.row.setAttribute('aria-expanded', 'false');
      f.dispose();
      f.el.remove();
    }
    if (tell && was > flyouts.length) options.onSubmenuClose?.();
  };
  // its button says it is open while it is (`aria-expanded` on the anchor: a menu button's state)
  options.anchor?.setAttribute('aria-expanded', 'true');
  // The preview of the row now active (`onActive`'s end), over every level.
  let activeEnd: (() => void) | undefined;
  let activeDepth = -1;
  let activeItem: ContextMenuItem | undefined;
  const endActive = () => {
    const end = activeEnd;
    activeEnd = undefined;
    activeDepth = -1;
    activeItem = undefined;
    end?.();
  };
  // A focus the menu gives itself as a level opens (its chosen or first row): no preview, only the person's own move
  let quiet = false;
  const focusQuietly = (row: HTMLElement | null) => {
    quiet = true;
    try {
      row?.focus({ preventScroll: true });
    } finally {
      quiet = false;
    }
  };
  const activate = (item: ContextMenuItem, depth: number) => {
    if (quiet) return;
    // the same row again (a pointer over its inner parts, a focus after the pointer): its preview stays as it is
    if (item === activeItem) return;
    endActive();
    activeItem = item;
    if (!item.disabled) {
      activeEnd = item.onActive?.() || undefined;
      activeDepth = depth;
    }
  };
  const close = () => {
    if (closed) return;
    closed = true;
    endActive();
    if (options.anchor && openByAnchor.get(options.anchor) === close) openByAnchor.delete(options.anchor);
    options.anchor?.setAttribute('aria-expanded', 'false');
    stopTimer();
    // the focus in a flyout (a choice there, Tab) is lost with it: put back all the same
    const active = menu.ownerDocument.activeElement;
    const hadFocus = !!active && (menu.contains(active) || flyouts.some((f) => f.el.contains(active)));
    closeFlyouts(0, false);
    // Its listeners go with its scope.
    dispose();
    restore(hadFocus ? menu.ownerDocument.body : menu);
    menu.remove();
    unmount();
    onClose?.();
  };

  /** One level's element for `list`; `depth` 0 is the menu, 1 its flyout, and so on. */
  const level = (list: readonly ContextMenuItem[], depth: number): HTMLElement => {
    const icons = list.some((i) => i.icon || i.picture);
    const title = depth === 0 ? options.title : undefined;
    const tools = depth === 0 ? options.titleTools : undefined;
    const checks = list.some((i) => i.checked !== undefined);
    // a choice's rows keep the check's slot on every row (the labels hold their column); an on-off row's slot is its
    // own: a menu with one toggle gives the other rows no empty column
    const radios = list.some((i) => i.checked !== undefined && !i.toggle);
    const rowOf = new Map<Element, ContextMenuItem>();
    const choose = (item: ContextMenuItem, row: HTMLElement, fromKeys: boolean) => {
      if (item.disabled) return;
      // a press opens a flyout with the focus in it only when it holds a choice (on its chosen row, context-menu §1);
      // else as before: the focus goes in from the keyboard only
      if (item.items?.length) return openFlyout(item, row, depth, fromKeys || hasChoice(item.items));
      close();
      item.run();
    };
    const el = (
      <div
        class={classes.menu}
        role="menu"
        data-msui-theme={theme}
        data-icons={icons ? '' : undefined}
        onKeyDown={(e: KeyboardEvent) => {
          if (e.defaultPrevented) return;
          // the title's tools are reached by ↑ from the first row only: Home, End, ↓ from the menu itself (opened by the
          // pointer) and ↓'s wrap from the last row go to the rows
          if (tools || e.target === el) {
            const rows = menuItems(el).filter((i) => !i.hasAttribute('data-step'));
            const last = rows[rows.length - 1];
            const to =
              e.key === 'Home' || (e.key === 'ArrowDown' && (e.target === el || e.target === last))
                ? rows[0]
                : e.key === 'End'
                  ? last
                  : undefined;
            if (to) {
              e.preventDefault();
              return to.focus({ preventScroll: true });
            }
          }
          const row = (e.target as Element).closest?.('[role^="menuitem"]') ?? null;
          const item = row && rowOf.get(row);
          if (e.key === 'ArrowRight' && item?.items?.length && !item.disabled) {
            e.preventDefault();
            openFlyout(item, row as HTMLElement, depth, true);
          } else if (e.key === 'ArrowLeft' && depth > 0) {
            // back to the row this flyout came from: the flyout alone closed
            e.preventDefault();
            const from = flyouts[depth - 1]?.row;
            closeFlyouts(depth - 1);
            from?.focus({ preventScroll: true });
          } else menuKeys(e);
        }}
        onContextMenu={(e: Event) => e.preventDefault()}
        onPointerEnter={stopTimer}
        // off the level (into its flyout, whose own enter takes over, or away): no rest runs after
        onPointerLeave={stopTimer}
        aria-label={title}
      >
        {title ? (
          <>
            {/* with tools (a path's widen and narrow) the words are a cut span of their own, the tools after them */}
            <div
              class={classes.title}
              role="presentation"
              title={tools ? undefined : title}
              data-tools={tools ? '' : undefined}
            >
              {tools ? (
                <span class={classes.titleText} title={title}>
                  {title}
                </span>
              ) : (
                title
              )}
              {tools?.()}
            </div>
            <div class={classes.separator} role="separator" />
          </>
        ) : null}
        {list.map((item, index) => {
          let row!: HTMLElement;
          const rest = (e?: PointerEvent) => {
            if (restMs <= 0) return;
            const open = flyouts[depth];
            if (open?.row === row) return stopTimer();
            const sub = !item.disabled && item.items?.length ? item : undefined;
            // a row with a submenu opens it; another row closes this level's flyout
            if (!sub && !open) return;
            const act = () => {
              timer = timerRow = undefined;
              if (sub) openFlyout(sub, row, depth, false);
              else closeFlyouts(depth);
            };
            if (open) {
              // a flyout from another row: kept while the pointer heads into it (each move restarts the wait), switched
              // once it stops or turns away
              stopTimer();
              const to = e ? { x: e.clientX, y: e.clientY } : undefined;
              const from = to && pointer.find((p) => p.x !== to.x || p.y !== to.y);
              if (from && to && aimsAt(from, to, open.el.getBoundingClientRect())) {
                timerRow = row;
                timer = DomHost.setTimeout(act, AimStopMs);
              } else act();
              return;
            }
            if (timerRow === row) return;
            stopTimer();
            timerRow = row;
            timer = DomHost.setTimeout(act, restMs);
          };
          row = (
            <button
              type="button"
              role={item.checked === undefined ? 'menuitem' : item.toggle ? 'menuitemcheckbox' : 'menuitemradio'}
              aria-checked={item.checked === undefined ? undefined : String(item.checked)}
              aria-haspopup={item.items?.length ? 'menu' : undefined}
              aria-expanded={item.items?.length ? 'false' : undefined}
              tabIndex={-1}
              class={classes.row}
              aria-disabled={item.disabled ? 'true' : undefined}
              aria-description={item.disabled || undefined}
              data-tip={item.disabled}
              onClick={(e: MouseEvent) => choose(item, row, e.detail === 0)}
              onFocus={() => activate(item, depth)}
              onPointerOver={(e: PointerEvent) => {
                activate(item, depth);
                rest(e);
              }}
              // a menu that opened under a still pointer gets no pointerover for its row: the first move is the rest's start
              onPointerMove={rest}
            >
              {icons ? <span class={classes.slot}>{pictureOf(item)}</span> : null}
              <span class={classes.label}>{item.label}</span>
              {item.shortcut && item.items?.length ? (
                // both: one trailing cell (the row's columns stay), the key then the arrow in its slot
                <span style="display: inline-flex; align-items: center">
                  <kbd class={classes.keys}>{keyHint(item.shortcut)}</kbd>
                  <span class={classes.check} data-submenu-arrow="">
                    <Icon name="chevron-right" />
                  </span>
                </span>
              ) : item.shortcut ? (
                <kbd class={classes.keys}>{keyHint(item.shortcut)}</kbd>
              ) : item.items?.length ? (
                // a submenu's arrow at the row's end, as menus have it (the label never carries it)
                <span class={classes.check} data-submenu-arrow="">
                  <Icon name="chevron-right" />
                </span>
              ) : checks && (radios || item.checked !== undefined) ? (
                <span class={classes.check}>{item.checked ? <Icon name="check" /> : null}</span>
              ) : (
                <span />
              )}
            </button>
          ) as HTMLElement;
          rowOf.set(row, item);
          // a separator is no row (the arrows skip it); none above the first item
          return item.separated && index > 0 ? (
            <>
              <div class={classes.separator} role="separator" />
              {row}
            </>
          ) : (
            row
          );
        })}
      </div>
    ) as HTMLElement;
    return el;
  };

  const openFlyout = (item: ContextMenuItem, row: HTMLElement, depth: number, focus: boolean) => {
    stopTimer();
    const open = flyouts[depth];
    if (open?.row === row) {
      if (focus) focusQuietly(startRow(open.el));
      return;
    }
    closeFlyouts(depth);
    const parent = row.closest<HTMLElement>('[role="menu"]')!;
    let stop = () => {};
    let el!: HTMLElement;
    createRoot((d) => {
      stop = d;
      el = level(item.items!, depth + 1);
      // A layer of its own inside the menu's (dismiss.ts): Escape closes this flyout back to its row (anywhere in the
      // menu: the innermost layer takes it), a press elsewhere is the menu's own, a press on the row its click's.
      dismissable({
        layer: () => el,
        anchor: row,
        outside: false,
        // Tab in a flyout closes the whole menu (its rows are no Tab stops; the focus goes back where it was)
        tab: true,
        close: (reason) => (reason === 'tab' ? close() : closeFlyouts(depth)),
        refocus: () => row,
        ownsKey: (e) => isInside(e, parent),
      });
    });
    // a long list scrolls inside the window
    el.style.maxHeight = `${window.innerHeight - 8}px`;
    el.style.overflowY = 'auto';
    mount.append(el);
    // the row names what it opens, the flyout what it came from (ARIA's menu button pattern)
    row.id ||= `msui-cm-row-${++flyoutIds}`;
    el.id = `msui-cm-sub-${flyoutIds}`;
    el.setAttribute('aria-labelledby', row.id);
    row.setAttribute('aria-controls', el.id);
    row.setAttribute('aria-expanded', 'true');
    flyouts[depth] = { el, row, dispose: stop };
    // Beside the row, the menu staying: on the side with room (context-menu §2), its top at the row's (less the menu's
    // padding); kept inside the window.
    const r = row.getBoundingClientRect();
    const p = parent.getBoundingClientRect();
    const h = el.offsetHeight;
    const side = flyoutSide(p, el.offsetWidth, window.innerWidth);
    const x = side.x;
    // no side holds it whole: as wide as the roomier side, never over its parent
    // (its rows' labels cut with an ellipsis, `data-narrow`: nothing drawn past its edge)
    if (side.width !== undefined) {
      el.dataset.narrow = '';
      el.style.cssText += `min-width: 0; max-width: ${side.width}px; overflow-x: hidden`;
    }
    const top = r.top - 6;
    const y = top + h > window.innerHeight - 4 ? Math.max(4, Math.min(top, r.bottom + 6 - h)) : Math.max(4, top);
    el.style.transform = `translate(${Math.round(x)}px, ${Math.round(y)}px)`;
    if (focus) focusQuietly(startRow(el));
  };

  let menu!: HTMLElement;
  createRoot((d) => {
    dispose = d;
    menu = level(items, 0);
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
          if (!closed && moved && row && (menu.contains(row) || flyouts.some((f) => f.el.contains(row)))) {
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
    // after the rows' own handlers (bubbling): a row reads where the pointer was before this move
    on<PointerEvent>(window, 'pointermove', (e) => {
      pointer.unshift({ x: e.clientX, y: e.clientY });
      if (pointer.length > 3) pointer.length = 3;
    });
  });
  mount.append(menu);
  // Measured once, now: the flip at the window's edges.
  const w = menu.offsetWidth;
  const h = menu.offsetHeight;
  const left = at.alignEnd ? at.x - w : at.x;
  const x = at.alignEnd
    ? left < 4
      ? Math.min(window.innerWidth - w - 4, at.x)
      : left
    : left + w > window.innerWidth - 4
      ? Math.max(4, at.x - w)
      : left;
  const y = at.above
    ? (at.bottom ?? at.y) - h < 4
      ? Math.max(4, Math.min(at.y, window.innerHeight - 4 - h))
      : (at.bottom ?? at.y) - h
    : at.y + h > window.innerHeight - 4
      ? Math.max(4, (at.bottom ?? at.y) - h)
      : at.y;
  menu.style.transform = `translate(${Math.round(x)}px, ${Math.round(y)}px)`;
  // The chosen one of a choice first, else the first usable; opened by the pointer, the menu itself (no row ringed).
  if (options.pointer) {
    menu.tabIndex = -1;
    menu.focus({ preventScroll: true });
  } else focusQuietly(startRow(menu));
  if (options.anchor) openByAnchor.set(options.anchor, close);
  return close;
}

/**
 * How far the pointer moves from its press before a release over a row runs it (px): a still click does not. A held
 * press that moves past it is a drag, not a hold (`installMenuRoutes`).
 */
export const DragSlopPx = 4;

/** The press opening a menu now (`installMenuPress`): where it was, and its button. */
let activePress: { readonly x: number; readonly y: number; readonly anchor: HTMLElement } | undefined;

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
          activePress = { x: e.clientX, y: e.clientY, anchor: button };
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
  return () => {
    for (const off of offs) off();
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
function mountFor(root: HTMLElement): { mount: HTMLElement; unmount: () => void } {
  let skewed = false;
  for (let el: Element | null = root; el && !skewed; el = el.parentElement) skewed = containsFixed(el);
  if (!skewed) return { mount: root, unmount() {} };
  const doc = root.ownerDocument;
  const wrap = doc.createElement('div');
  wrap.style.display = 'contents';
  const ui = root.closest<HTMLElement>('.msui-root');
  const theme = root.closest<HTMLElement>('[data-msui-theme]');
  if (ui) {
    wrap.className = ui.className;
    // the host's token overrides on the root (custom properties inherit to the menu)
    if (ui.getAttribute('style')) wrap.style.cssText += ui.getAttribute('style');
  } else wrap.classList.add('msui-root');
  if (theme) wrap.setAttribute('data-msui-theme', theme.getAttribute('data-msui-theme') ?? '');
  const node = root.getRootNode();
  (typeof ShadowRoot !== 'undefined' && node instanceof ShadowRoot ? node : doc.body).append(wrap);
  return { mount: wrap, unmount: () => wrap.remove() };
}

/** A row's slot: its picture (a swatch, its own view), else its icon. */
function pictureOf(item: ContextMenuItem): Child {
  const p = item.picture;
  if (p === undefined) return item.icon ? <Icon name={item.icon} /> : null;
  if (typeof p === 'function') return p();
  return <span class={classes.swatch} style={{ background: p.color }} />;
}
