/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The one menu level (context-menu §1, §2): a menu's rows, its keys, its flyouts beside their rows on the side with
// room, menu aim and a row's preview. A context menu (`openContextMenu`) places it at a point; a toolbar's menu places
// it in its floating layer under its button. Each is the level's host: where it is, how it closes, where the focus goes.

import { pointInPolygon2D } from '@molstar/core/math/geometry/polygon';
import {
  type Child,
  createRoot,
  DomHost,
  deepActiveElement,
  focusFirstItem,
  isInside,
  menuItems,
  menuKeys,
  on,
  onCleanup,
  setAttr,
  setText,
  watch,
} from '../../dom/index.js';
import { inputRest } from '../../input/rest.js';
import {
  type Action,
  type ActionNow,
  type ActionReader,
  type ActionSource,
  actionKeys,
  actionNow,
  isCommandAction,
  readAction,
} from '../action/action.js';
import { Icon } from '../icon/icon.js';
import { dismissable } from '../popover/dismiss.js';
import { classes } from './_generated/context-menu.module.css.js';

/**
 * Where an action stands in a menu, and what else its row holds. The action's `on` makes it an on-off row
 * (`menuitemcheckbox`: a check at the row's end while on) or, with `choice`, one of a single choice.
 */
export interface MenuPlace {
  id: string;
  /**
   * Its picture in the icon's slot, in place of an icon: a data color as a swatch (`{ color }`, a CSS color: a theme's
   * or a layer's), or a small view of its own (a type's glyph). A menu with a picture keeps the slot for every row.
   */
  picture?: MenuPicture;
  /** Quiet text at the row's end, shown as it is (a value); the action's key is shown over it. */
  hint?: string;
  /**
   * One of a single choice (`menuitemradio`): the one that is `on` in the accent with a check at the row's end. Set on
   * every item of the choice, each with its `on`.
   */
  choice?: boolean;
  /** Consecutive rows of one `group` stand together, a separator between it and the row before. */
  group?: string;
  /** It starts a group of its own: a separator above it (a menu's "Show all" and "Hide all" after its choices). */
  separated?: boolean;
  /** A heading over the group it starts (in place of the separator; over the first row too): small muted text. */
  heading?: string;
  /**
   * A submenu: a flyout beside this row (right of it, left of the menu where there is no room), the menu staying open
   * and the row `aria-expanded`. A click, →, Enter, Space or the pointer resting on the row (`restMs`) opens it; ← or
   * Escape in it closes it alone (the focus back on the row, whatever side it opened on), a choice in it closes the
   * whole menu. The action of such a row is not run. A function: the rows built when the submenu opens, called once each
   * time it opens (the row draws its arrow without calling it).
   */
  items?: readonly MenuItem[] | (() => readonly MenuItem[]);
  /**
   * The row took the focus or the pointer (a preview of its choice): each time, in the flyouts too. A function it returns
   * ends the preview: called when another row takes the focus or the pointer (a greyed one too), and when the menu closes
   * (a choice, Escape, a press outside), before a choice's run.
   */
  onActive?(): void | (() => void);
}

/**
 * A menu's row: an action (action §1) and its place. Its words, its state and its reason are followed while the menu is
 * open; one that names a command nobody registered has no row.
 */
export type MenuItem = Action & MenuPlace;

/** A row's picture: a data color's swatch, or a view of its own. */
export type MenuPicture = { readonly color: string } | (() => Child);

/** How a menu's levels behave, and what their host gives them. */
export interface MenuLevelOptions {
  /** Reads the rows that name a command (action §2). */
  readonly source?: ActionSource;
  /**
   * What the first level shows above its rows (a context menu's title row and its separator): no row; controls in it
   * marked `data-step` are reached by ↑ from the first row only, never the row a level opens on.
   */
  readonly header?: () => Child;
  /** The class a data color's swatch takes (`picture: { color }`: a context menu's look; none, no swatch). */
  readonly swatch?: string;
  /** The first level's accessible name (a context menu's title, a toolbar's menu: its button's name). */
  readonly label?: string;
  /** How long the pointer rests on a submenu's row before its flyout opens (`ContextMenuOptions.restMs`). */
  readonly restMs?: number;
  /**
   * A submenu's row opens its flyout as the pointer comes to it, no rest (a menu that itself opened on hover: a
   * toolbar's). Menu aim is the same.
   */
  readonly openOnHover?: boolean;
  /** A flyout closed alone (`ContextMenuOptions.onSubmenuClose`). */
  readonly onSubmenuClose?: () => void;
  /** The theme each level declares (context-menu §5), if any. */
  readonly theme?: string;
  /** Where the flyouts go (read as the first opens). */
  mount(): HTMLElement;
  /** The scale of the frame they are placed in (a root shown scaled, styles §10); default 1. */
  readonly scale?: number;
  /**
   * The flyouts are manual popovers, in the top layer: the first level is in one (a toolbar's menu in its floating
   * layer), and a flyout outside it would draw under it.
   */
  readonly popovers?: boolean;
  /** The first level is placed by its host, in its flow (a floating layer), not at a point of the window. */
  readonly hosted?: boolean;
  /**
   * The arrow back from the first level toward what it opened from (a menu beside a vertical bar: ← for a menu on the
   * right, → for one on the left, by the `data-side` of the layer it is in).
   */
  readonly back?: () => void;
  /** Closes the whole menu: a choice, Tab in a flyout. */
  close(): void;
  /** Where the focus goes when Tab in a flyout closed the menu, where the host's close does not move it at once. */
  readonly tabTo?: () => HTMLElement | undefined;
}

/** A menu's levels: the first, and its flyouts. */
export interface MenuLevels {
  /** The first level (`role="menu"`). */
  readonly el: HTMLElement;
  /** Whether `node` is in the first level or a flyout. */
  contains(node: Node | null): boolean;
  /** The focus on the first level's start row (a choice's chosen, else the first usable), with no preview. */
  focusStart(): void;
  /** Closes the flyouts (not told as `onSubmenuClose`), ends the preview and any pending rest. */
  closeAll(): void;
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

/** An open flyout: its element, the row it opened from, its scope's end. */
interface Flyout {
  readonly el: HTMLElement;
  readonly row: HTMLElement;
  /** Its rows, as built when it opened. */
  readonly rows: readonly MenuItem[];
  readonly dispose: () => void;
}

/** Ids for the flyouts and their rows. */
let flyoutIds = 0;

/** A row as its level has it: its item, and its action read. */
interface MenuRow {
  readonly item: MenuItem;
  readonly reader: ActionReader;
}

/** Whether a row opens a submenu: rows given, or a function that builds them as it opens (never called here). */
const hasSubmenu = (item: MenuItem) => typeof item.items === 'function' || !!item.items?.length;

/** What a row turns, or none: a row with a submenu says no state (context-menu §1), its rows do. */
const stateOf = ({ item, first }: { readonly item: MenuItem; readonly first: ActionNow }) =>
  hasSubmenu(item) ? undefined : first.on;

/** A submenu's rows: built now when given as a function (context-menu §2, A submenu built when it opens). */
export const submenuRows = (item: MenuItem): readonly MenuItem[] =>
  typeof item.items === 'function' ? item.items() : (item.items ?? []);

/** The arrow back toward what a first level opened from, by the side its layer was placed on (`data-side`). */
const backKey = (side: string | undefined) =>
  side === 'right' ? 'ArrowLeft' : side === 'left' ? 'ArrowRight' : undefined;

/**
 * A menu's first level and its flyouts (context-menu §1, §2), made in the caller's scope (they close with it). ↓ ↑ Home
 * End move between rows (wrapping), →, Enter, Space, a click or the pointer's rest (or its arrival, `openOnHover`)
 * opens a row's flyout beside it, on the side with room; ← or Escape closes a flyout to its row; Tab in a
 * flyout closes the menu; a choice closes the menu (`close`), then runs. With a flyout open, another row takes over at
 * once unless the pointer heads into the flyout (menu aim). The focus is the host's to give (`focusStart`).
 */
export function menuLevels(items: readonly MenuItem[], options: MenuLevelOptions): MenuLevels {
  const restMs = options.restMs ?? DefaultRestMs;
  const theme = options.theme;
  const input = inputRest();
  // The open flyouts: `flyouts[d]` hangs from a row of level `d` (the first level is 0).
  const flyouts: Flyout[] = [];
  let timer: unknown;
  let timerRow: HTMLElement | undefined;
  // Where the pointer was at its last move (menu aim: where it came from).
  let last: Point | undefined;
  /** Whether a level holds a choice with a chosen row that can be picked (a toggle on is none). */
  const hasChoice = (items: readonly MenuItem[]) =>
    items.some((i) => {
      if (!i.choice) return false;
      const now = actionNow(i, options.source);
      return !!now?.on && !now.reason;
    });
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
  // The preview of the row now active (`onActive`'s end), over every level.
  let activeEnd: (() => void) | undefined;
  let activeDepth = -1;
  let activeItem: MenuItem | undefined;
  const endActive = () => {
    const end = activeEnd;
    activeEnd = undefined;
    activeDepth = -1;
    activeItem = undefined;
    end?.();
  };
  // A focus the menu gives itself as a level opens (its chosen or first row): no preview, only the person's own move
  let quiet = false;
  // where a level opens (context-menu §1): the chosen one of a choice, else its first usable row (a toggle on is none;
  // a header's controls are no rows to open on)
  const focusStartOf = (level: HTMLElement) => {
    quiet = true;
    try {
      focusFirstItem(level, true, '[data-step]');
    } finally {
      quiet = false;
    }
  };
  const activate = ({ item, reader }: MenuRow, depth: number) => {
    if (quiet) return;
    // the same row again (a pointer over its inner parts, a focus after the pointer): its preview stays as it is
    if (item === activeItem) return;
    endActive();
    activeItem = item;
    if (!reader.now()?.reason) {
      activeEnd = item.onActive?.() || undefined;
      activeDepth = depth;
    }
  };
  // Hover (a row's preview, the rest, menu aim) is a mouse's or a pen's: a touch's pointerover, sent before its tap,
  // previews nothing and opens nothing (the tap does). A level that opens on hover takes a mouse's alone, as the menu
  // it is in opened on a mouse's hover only.
  const hovers = (e: PointerEvent) => e.pointerType !== 'touch' && (!options.openOnHover || e.pointerType === 'mouse');
  // Starts watching the host's placement of the first level (set below, once the level is made).
  let watchHost = () => {};
  const closeAll = () => {
    stopTimer();
    endActive();
    closeFlyouts(0, false);
  };

  /** One level's element for `list`; `depth` 0 is the first, 1 its flyout, and so on. */
  const level = (items: readonly MenuItem[], depth: number): HTMLElement => {
    const { source } = options;
    const list: (MenuRow & { readonly first: ActionNow })[] = [];
    for (const item of items) {
      const reader = readAction(item, source);
      // a command made when wanted is made now: the menu is placed once, with its rows in it
      if (!reader.now() && isCommandAction(item)) source?.resolve(item);
      const first = reader.now();
      if (first) list.push({ item, reader, first });
    }
    const icons = list.some((i) => i.first.icon || i.item.picture);
    const header = depth === 0 ? options.header : undefined;
    const checks = list.some((i) => stateOf(i) !== undefined);
    // a choice's rows keep the check's slot on every row (the labels hold their column); an on-off row's slot is its
    // own: a menu with one toggle gives the other rows no empty column
    const radios = list.some((i) => stateOf(i) !== undefined && i.item.choice);
    // Each row's item and its rest (the pointer over it, or its first move: below, one listener a level, not one a row)
    const rowOf = new Map<Element, readonly [MenuRow, (e: PointerEvent) => void]>();
    const rowAt = (e: Event) => rowOf.get((e.target as Element).closest?.('[role^="menuitem"]') as Element);
    const choose = ({ item, reader }: MenuRow, row: HTMLElement, fromKeys: boolean) => {
      if (reader.now()?.reason) return;
      // a press opens a flyout with the focus in it only when it holds a choice (on its chosen row, context-menu §1);
      // else as before: the focus goes in from the keyboard only
      if (hasSubmenu(item)) return openFlyout(item, row, depth, fromKeys || hasChoice);
      // the preview ends before the choice runs (context-menu §4), whenever the host's close takes the levels
      endActive();
      options.close();
      reader.press();
    };
    const el = (
      <div
        class={classes.menu}
        role="menu"
        data-msui-theme={theme}
        data-icons={icons ? '' : undefined}
        data-hosted={depth === 0 && options.hosted ? '' : undefined}
        onKeyDown={(e: KeyboardEvent) => {
          if (e.defaultPrevented) return;
          // the title's tools are reached by ↑ from the first row only: Home, End, ↓ from the menu itself (opened by the
          // pointer) and ↓'s wrap from the last row go to the rows
          if (header || e.target === el) {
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
          const at = row && rowOf.get(row)?.[0];
          const item = at && !at.reader.now()?.reason ? at.item : undefined;
          // → opens a row's flyout and ← goes back, whatever side the flyout took (as native menus)
          if (e.key === 'ArrowRight' && item && hasSubmenu(item)) {
            e.preventDefault();
            openFlyout(item, row as HTMLElement, depth, true);
          } else if (e.key === 'ArrowLeft' && depth > 0) {
            // back to the row this flyout came from: the flyout alone closed
            e.preventDefault();
            const from = flyouts[depth - 1]?.row;
            closeFlyouts(depth - 1);
            from?.focus({ preventScroll: true });
          } else if (
            !depth &&
            options.back &&
            // the first level's way back to what it opened from: toward it, by the side its layer took
            e.key === backKey(el.closest<HTMLElement>('[data-side]')?.dataset.side)
          ) {
            e.preventDefault();
            options.back();
          } else menuKeys(e);
        }}
        onContextMenu={(e: Event) => e.preventDefault()}
        onFocusIn={(e: FocusEvent) => {
          const at = rowAt(e);
          if (at) activate(at[0], depth);
        }}
        aria-label={depth === 0 ? options.label : undefined}
      >
        {header?.()}
        {list.map((entry, index) => {
          const { item, reader, first } = entry;
          let row!: HTMLElement;
          const rest = (e: PointerEvent) => {
            if (restMs <= 0 && !options.openOnHover) return;
            const open = flyouts[depth];
            if (open?.row === row) return stopTimer();
            const sub = !reader.now()?.reason && hasSubmenu(item) ? item : undefined;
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
              if (last && aimsAt(last, { x: e.clientX, y: e.clientY }, open.el.getBoundingClientRect())) {
                timerRow = row;
                timer = DomHost.setTimeout(act, AimStopMs);
              } else act();
              return;
            }
            if (options.openOnHover) return act();
            if (timerRow === row) return;
            stopTimer();
            timerRow = row;
            timer = DomHost.setTimeout(act, restMs);
          };
          const on = stateOf(entry);
          const keys = actionKeys(first);
          const text = keys ? (
            // out of the row's name: said as its shortcut (`aria-keyshortcuts`)
            <kbd class={classes.hint} aria-hidden="true">
              {keys.shown}
            </kbd>
          ) : item.hint ? (
            <span class={classes.hint}>{item.hint}</span>
          ) : null;
          const mark = hasSubmenu(item) ? (
            // a submenu's arrow at the row's end, as menus have it (the label never carries it)
            <span class={classes.check} data-submenu-arrow="">
              <Icon name="chevron-right" />
            </span>
          ) : checks && (radios || on !== undefined) ? (
            // drawn on every checkable row, shown while checked (a state changes it in place)
            <span class={classes.check}>{on !== undefined ? <Icon name="check" /> : null}</span>
          ) : null;
          const words = document.createTextNode(first.label);
          row = (
            <button
              type="button"
              role={on === undefined ? 'menuitem' : item.choice ? 'menuitemradio' : 'menuitemcheckbox'}
              aria-haspopup={hasSubmenu(item) ? 'menu' : undefined}
              aria-expanded={hasSubmenu(item) ? 'false' : undefined}
              aria-keyshortcuts={keys?.aria}
              tabIndex={-1}
              class={classes.row}
              data-menu-row=""
              onClick={(e: MouseEvent) => choose(entry, row, e.detail === 0)}
            >
              {icons ? <span class={classes.slot}>{pictureOf(item, first, options.swatch)}</span> : null}
              <span class={classes.label}>{words}</span>
              {text && mark ? (
                // both: one trailing cell (the row's columns stay), the text then the mark in its slot
                <span style="display:inline-flex;align-items:center">
                  {text}
                  {mark}
                </span>
              ) : (
                (text ?? mark ?? <span />)
              )}
            </button>
          ) as HTMLElement;
          const render = () => {
            const now = reader.now();
            // its command gone while the menu is open: its row too
            if (!now) return setAttr(row, 'hidden', true);
            setText(words, now.label);
            setAttr(row, 'hidden', undefined);
            setAttr(row, 'aria-checked', on === undefined ? undefined : String(!!now.on));
            setAttr(row, 'aria-disabled', now.reason ? 'true' : undefined);
            setAttr(row, 'aria-description', now.reason);
            setAttr(row, 'data-tip', now.reason);
            // a greyed row's reason beside the menu, never over the next rows (context-menu §1)
            setAttr(row, 'data-tip-side', now.reason ? 'right' : undefined);
          };
          if (reader.sources.length) watch([...reader.sources], render);
          else render();
          rowOf.set(row, [entry, rest]);
          const starts = item.group !== list[index - 1]?.item.group;
          // a heading or a separator is no row (the arrows skip it); no separator above the first item
          return item.heading && (item.group === undefined || starts) ? (
            <>
              <div class={classes.heading} role="presentation" data-first={index === 0 ? '' : undefined}>
                {item.heading}
              </div>
              {row}
            </>
          ) : (item.separated || starts) && index > 0 ? (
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
    // The pointer over a row: its preview, and its rest; a menu that opened under a still pointer starts neither until
    // its first move (input §1). In the level's scope (gone with it, held while paused).
    on<PointerEvent>(el, 'pointerover', (e) => {
      const at = hovers(e) && rowAt(e);
      if (!at) return;
      input.over((e.target as Element).closest('[role^="menuitem"]')!, () => activate(at[0], depth));
      if (input.moved) at[1](e);
    });
    on<PointerEvent>(el, 'pointermove', (e) => {
      const at = input.moved && hovers(e) && rowAt(e);
      if (at) at[1](e);
    });
    // off the level (into its flyout, whose own enter takes over, or away): no rest runs after
    on(el, 'pointerenter', stopTimer);
    on(el, 'pointerleave', stopTimer);
    return el;
  };

  /** `focus`: whether the focus goes in, or by its rows (`hasChoice`: a press goes in to a chosen row). */
  const openFlyout = (
    item: MenuItem,
    row: HTMLElement,
    depth: number,
    focus: boolean | ((rows: readonly MenuItem[]) => boolean),
  ) => {
    stopTimer();
    watchHost();
    const open = flyouts[depth];
    if (open?.row === row) {
      if (focus === true || (focus && focus(open.rows))) focusStartOf(open.el);
      return;
    }
    closeFlyouts(depth);
    // its rows built once as it opens
    const rows = submenuRows(item);
    const parent = row.closest<HTMLElement>('[role="menu"]')!;
    let stop = () => {};
    let el!: HTMLElement;
    createRoot((d) => {
      stop = d;
      el = level(rows, depth + 1);
      // A layer of its own inside the menu's (dismiss.ts): Escape closes this flyout back to its row (anywhere in the
      // menu: the innermost layer takes it), a press elsewhere is the menu's own, a press on the row its click's.
      dismissable({
        layer: () => el,
        anchor: row,
        outside: false,
        // Tab in a flyout closes the whole menu (its rows are no Tab stops; the focus goes back where it was)
        tab: true,
        close: (reason) => (reason === 'tab' ? options.close() : closeFlyouts(depth)),
        refocus: (reason) => (reason === 'tab' ? options.tabTo?.() : row),
        ownsKey: (e) => isInside(e, parent),
      });
    });
    // a long list scrolls inside the window (in the top layer: by its stylesheet, which a host may bound further)
    const k = options.scale ?? 1;
    if (!options.popovers) el.style.maxHeight = `${window.innerHeight / k - 8}px`;
    el.style.overflowY = 'auto';
    if (options.popovers) el.setAttribute('popover', 'manual');
    options.mount().append(el);
    if (options.popovers) el.showPopover?.();
    // the row names what it opens, the flyout what it came from (ARIA's menu button pattern)
    row.id ||= `msui-cm-row-${++flyoutIds}`;
    el.id = `msui-cm-sub-${flyoutIds}`;
    el.setAttribute('aria-labelledby', row.id);
    row.setAttribute('aria-controls', el.id);
    row.setAttribute('aria-expanded', 'true');
    flyouts[depth] = { el, row, rows, dispose: stop };
    // Beside the row, the menu staying: on the side with room (context-menu §2), its top at the row's (less the menu's
    // padding); kept inside the window.
    // in the mount's frame (the rects' screen px over its scale; the level's own size as laid out)
    const rr = row.getBoundingClientRect();
    const pr = parent.getBoundingClientRect();
    const r = { top: rr.top / k, bottom: rr.bottom / k };
    const p = { left: pr.left / k, right: pr.right / k };
    const winW = window.innerWidth / k;
    const winH = window.innerHeight / k;
    const h = el.offsetHeight;
    const side = flyoutSide(p, el.offsetWidth, winW);
    const x = side.x;
    // the side it took (a host's reading; the keys are the same on either side)
    el.dataset.side = x >= p.right ? 'right' : 'left';
    // no side holds it whole: as wide as the roomier side, never over its parent
    // (its rows' labels cut with an ellipsis, `data-narrow`: nothing drawn past its edge)
    if (side.width !== undefined) {
      el.dataset.narrow = '';
      el.style.cssText += `min-width:0;max-width:${side.width}px;overflow-x:hidden`;
    }
    const top = r.top - 6;
    const y = top + h > winH - 4 ? Math.max(4, Math.min(top, r.bottom + 6 - h)) : Math.max(4, top);
    el.style.transform = `translate(${Math.round(x)}px, ${Math.round(y)}px)`;
    if (focus === true || (focus && focus(rows))) focusStartOf(el);
  };

  const el = level(items, 0);
  // after the rows' own handlers (bubbling): a row reads where the pointer was before this move
  on<PointerEvent>(window, 'pointermove', (e) => {
    last = { x: e.clientX, y: e.clientY };
  });
  // A flyout is placed once, beside its row (context-menu §2): what it hangs from moving (its level scrolled, the window
  // resized or scrolled, the first level placed again by its host) closes it, and the deeper ones; the focus in one goes
  // to the row it opened from (dom §7).
  const drop = (from: number) => {
    if (flyouts.length <= from) return;
    const active = deepActiveElement();
    const row = flyouts[from].row;
    const had = !!active && flyouts.slice(from).some((f) => f.el.contains(active));
    closeFlyouts(from);
    if (had) row.focus({ preventScroll: true });
  };
  on(window, 'resize', () => drop(0));
  on(
    window,
    'scroll',
    (e) => {
      // a flyout's own list scrolled: the flyouts beside its rows; the page or what holds the first level (the first
      // level itself): all. Another panel's scroll (one a row's preview scrolls) moves nothing they hang from.
      const at = flyouts.findIndex((f) => f.el === e.target);
      if (at >= 0) drop(at + 1);
      else if ((e.target as Node | null)?.contains?.(el)) drop(0);
    },
    { capture: true },
  );
  // A host's floating layer moves the first level as its anchor moves (a scroll, a resize): watched once a flyout opens.
  let moves: MutationObserver | undefined;
  watchHost = () => {
    const layer = options.hosted && !moves ? el.closest('[popover]') : null;
    if (!layer || typeof MutationObserver === 'undefined') return;
    moves = new MutationObserver((records) => {
      if (records.some((r) => (r.target as Element).getAttribute('style') !== r.oldValue)) drop(0);
    });
    moves.observe(layer, { attributes: true, attributeFilter: ['style'], attributeOldValue: true });
  };
  onCleanup(() => {
    moves?.disconnect();
    closeAll();
  });
  return {
    el,
    contains: (node) => !!node && (el.contains(node) || flyouts.some((f) => f.el.contains(node))),
    focusStart: () => focusStartOf(el),
    closeAll,
  };
}

/** A row's slot: its picture (a swatch of `swatch`'s look, its own view), else its icon. */
function pictureOf(item: MenuItem, now: ActionNow, swatch: string | undefined): Child {
  const p = item.picture;
  if (p === undefined) return now.icon ? <Icon name={now.icon} /> : null;
  if (typeof p === 'function') return p();
  return swatch ? <span class={swatch} style={{ background: p.color }} /> : null;
}
