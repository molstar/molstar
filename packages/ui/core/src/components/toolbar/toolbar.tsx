/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, isState, KeyedSelector, type ReadonlyState } from '@molstar/core/reactive';
import {
  deepActiveElement,
  For,
  on,
  onActive,
  onCleanup,
  type Restartable,
  restartable,
  rovingFocus,
  Show,
  setAttr,
  type WatchSource,
  watch,
} from '../../dom/index.js';
import { inputRest } from '../../input/rest.js';
import { held, state } from '../../state.js';
import { Icon, type IconRef } from '../icon/icon.js';
import { type MenuItem, type MenuLevels, menuLevels } from '../context-menu/menu-level.js';
import { dismissable } from '../popover/dismiss.js';
import { Floating } from '../popover/floating.js';
import {
  type Action,
  type ActionReader,
  type ActionSource,
  actionKeys,
  actionName,
  actionTip,
  isCommandAction,
  isInert,
  type Live,
  readAction,
} from '../action/action.js';
import { actionWorking } from '../working/working.js';
import { captionName } from './caption-name.js';
import { classes } from './_generated/toolbar.module.css.js';
import { writeCutText } from '../cut-text/cut.js';

// A toolbar (styles §4.1, Toolbars): groups of square icon buttons, each group a block of its own (a surface), the gaps
// between blocks the grouping. WAI-ARIA's toolbar pattern (one Tab stop, the arrows move along it) and its menu button
// pattern (a button's menu opens from the keyboard at its first item, on hover with a mouse, on a tap on touch). A
// button's menu is the one menu level (`menuLevels`, context-menu §1, §2) in a floating layer by the button.

/** Where an action stands in a toolbar, and what else its button shows or opens. */
export interface ToolbarPlace {
  id: string;
  /**
   * A short text under the icon (`captions: 'below'`) or beside it (`'beside'`), read before the action's name ("12
   * picked, Pick"); a state is followed in place (the button, its focus and its open menu stay). One line: past 240px it is cut (styles §10), and the
   * button's tip says it whole while it is cut, before its title (a button with a menu, which shows no title tip:
   * alone, on the side away from the menu; styles §10, cut text).
   */
  caption?: string | ReadonlyState<string>;
  /**
   * The caption never cut (styles §10, a caption kept whole): no 240px bound, no cut and no tip for it; it takes the
   * room the bar is given and wraps onto as many lines as it needs, the button shrinking with that room and growing in
   * height, never past it. For words the person reads to act on the button (what a press agrees to), which a tip on
   * hover never shows on a touch screen.
   */
  captionWhole?: boolean;
  /**
   * How many there are of what it holds ("3" hidden tracks): a pill at the button's top right, and after its name for a
   * reader; none and 0: nothing drawn.
   */
  count?: Live<number | undefined>;
  /** Whether it shows (default true); a block whose buttons are all hidden goes too. */
  visible?: boolean | ReadonlyState<boolean>;
  /**
   * Its menu: it opens on hover (a mouse), on a tap (touch) and from the keyboard; the button shows a corner mark in
   * place of a tooltip. With an action that runs too, a click runs it and a tap opens the menu with that action first.
   */
  menu?: Live<readonly MenuItem[]>;
  /**
   * A small icon on the corner of the button's icon, in the button's color: a setting the button works at (a level a
   * mode works at); with a `caption` too, the caption stays clear of it and the button stays one item (one stop of the
   * toolbar's Tab, its caption and label its one accessible name, the badge hidden from a reader). On a button
   * with a menu it takes the corner mark's place; a tap on it opens the menu as the mark's does, a mouse click on it
   * runs the button's action (the menu opens on hover).
   */
  badge?: IconRef | ReadonlyState<IconRef | undefined>;
  /**
   * Called with its button once it is made (a mark another part reads: a view's handle); what it returns runs when the
   * button goes.
   */
  attach?(button: HTMLElement): void | (() => void);
}

/**
 * A toolbar's button: an action (action §1) and its place, pressed (`aria-pressed`) while the action is `on`. One that
 * names a command nobody registered has no button.
 */
export type ToolbarItem = Action & ToolbarPlace;

/** A block of buttons. */
export interface ToolbarGroup {
  id: string;
  /** The block's accessible name (`role="group"`). */
  label?: string;
  items: readonly ToolbarItem[];
}

/** Where menus open: above or below a horizontal bar, left or right of a vertical one (flipped at the window edge). */
export type ToolbarMenuSide = 'above' | 'below' | 'left' | 'right';

export interface ToolbarProps {
  /** Reads the buttons and rows that name a command (action §2): the app's command manager. */
  source?: ActionSource;
  groups: readonly ToolbarGroup[] | ReadonlyState<readonly ToolbarGroup[]>;
  /** `horizontal` (default): ← → move, ↓ ↑ open a menu. `vertical`: ↓ ↑ move, → ← open a menu. */
  orientation?: 'horizontal' | 'vertical';
  /** Default: `below` a horizontal bar, `right` of a vertical one. */
  menuSide?: ToolbarMenuSide;
  /** Where a caption goes: `below` the icon (default in a vertical bar) or `beside` it (in a horizontal one). */
  captions?: 'below' | 'beside';
  /**
   * How groups are told apart: `blocks` (default), each group a surface of its own, the gaps between them the grouping;
   * `separators`, one surface for the whole bar, a hairline between groups.
   */
  grouping?: 'blocks' | 'separators';
  /** Blocks that float over content (a canvas): raised, with a hairline and a shadow. */
  elevated?: boolean;
  'aria-label'?: string;
  class?: string;
}

/** Whether a press on the item runs something (not only opens its menu). */
const runs = (item: ToolbarItem) => isCommandAction(item) || !!item.run;

/** An item's action alone, as a menu's row has it: what it places is placed at `anchor`, the button it stands for. */
export function itemAction(item: ToolbarItem, anchor: () => HTMLElement): Action {
  const { label, icon } = item;
  if (isCommandAction(item)) {
    const { command, values, about } = item;
    return {
      command,
      ...(values ? { values } : {}),
      ...(about ? { about } : {}),
      ...(label ? { label } : {}),
      ...(icon ? { icon } : {}),
    };
  }
  const { keys, reason, on, danger, busy, progress, again, failed, run } = item;
  return {
    label: label!,
    ...(icon ? { icon } : {}),
    ...(keys ? { keys } : {}),
    ...(reason ? { reason } : {}),
    ...(on === undefined ? {} : { on }),
    ...(danger ? { danger } : {}),
    ...(busy ? { busy } : {}),
    ...(progress === undefined ? {} : { progress }),
    ...(again ? { again } : {}),
    ...(failed ? { failed } : {}),
    ...(run ? { run: () => item.run!(anchor()) } : {}),
  };
}

/**
 * A button's menu led by its own action (a tap's menu on touch; a folded toolbar's submenu, stage §3.2; id
 * `${item.id}:run`), unless the item only holds its menu or a row of the menu already is it (by id: the item's, or its
 * own row's). A row that only shares its label stays (a label is not an identity: two actions may read the same).
 */
export function withOwnAction(
  item: ToolbarItem,
  rows: readonly MenuItem[],
  anchor: () => HTMLElement,
): readonly MenuItem[] {
  if (!runs(item)) return rows;
  const id = `${item.id}:run`;
  for (const r of rows) if (r.id === id || r.id === item.id) return rows;
  return [{ ...itemAction(item, anchor), id, group: '\u0000own' }, ...rows];
}

const liveValue = <T,>(v: Live<T>): T => (isState(v) ? (v.value as T) : (v as T));

/**
 * A toolbar item as a row of a menu that stands for its toolbar (a folded one, a line's): its action, or, with a menu, a submenu of its rows led by that
 * action (`withOwnAction`: unless a row of the menu already is it, by id). Its menu and whether it shows as they are now
 * (the rows are built as the menu opens). Hidden items have none.
 */
export function toolRow(item: ToolbarItem, group: string, anchor: () => HTMLElement): MenuItem | undefined {
  if (item.visible !== undefined && !liveValue(item.visible)) return undefined;
  const row = { ...itemAction(item, anchor), id: item.id, group };
  const menu = item.menu === undefined ? undefined : liveValue(item.menu);
  return menu?.length ? ({ ...row, items: withOwnAction(item, menu, anchor) } as MenuItem) : row;
}

/** How long a press on a button with both an action and a menu is held before the menu opens (and it does not run). */
export const MenuHoldMs = 450;
/** How long a menu stays after the pointer leaves its button or itself: time to travel between them. */
export const MenuCloseDelayMs = 160;
/** A menu's distance from its button (px): a block's padding (`--msui-surface-pad`) and a unit clear of the block. */
const MenuGap = 8;
/** A menu's own padding (px, `--msui-surface-pad`): the menu shifts by it so its icon column is the button's icon's. */
const MenuPad = 4;

/** The open menu: whose, from where, and how it opened. */
interface OpenMenu {
  readonly item: ToolbarItem;
  readonly button: HTMLElement;
  /**
   * Opened from the keyboard or by a press (not by hover): the focus goes into it, on the chosen row of a choice, else
   * its first usable row (`focusFirstItem`).
   */
  readonly focus: boolean;
  /** Opened by a tap: the button's own action is its first row. */
  readonly touch: boolean;
}

/**
 * Which menu is open (one per toolbar) and its close timer. A button follows its own key of the open menu
 * (`KeyedSelector`): opening a menu writes to the button that opened it and the one that closed, not to every button.
 */
class ToolbarMenus {
  readonly open = state<OpenMenu | undefined>(undefined, Object.is);
  readonly shown = new KeyedSelector(derive(this.open, (o) => o?.item));
  /** The open menu's outer element (the menu and its submenus), while open. */
  el: HTMLElement | undefined;
  /** The open menu's levels (its first level and flyouts). */
  levels: MenuLevels | undefined;
  private readonly timer: Restartable;

  constructor() {
    // Scoped (dom §6): held while the toolbar is paused, dropped with it.
    this.timer = restartable(() => this.hide());
  }

  /** The open menu was opened (or entered) from the keyboard or a press, not only shown by hover. */
  private entered = false;

  show(item: ToolbarItem, button: HTMLElement, focus: boolean, touch = false) {
    this.keep();
    const current = this.open.value;
    if (current?.item === item && current.button === button) {
      // Open already (by hover): from the keyboard or a press, into it.
      if (focus) this.levels?.focusStart();
      this.entered ||= focus;
      return;
    }
    this.entered = focus;
    this.open.set({ item, button, focus, touch });
  }

  /**
   * A press on the button (or its mark): a menu it opened or entered before closes, the focus back on the button; one
   * only shown by hover, or none, opens with the focus in it.
   */
  press(item: ToolbarItem, button: HTMLElement, touch = false) {
    const current = this.open.value;
    if (current?.item === item && current.button === button && this.entered) {
      this.hide();
      button.focus({ preventScroll: true });
      return;
    }
    this.show(item, button, true, touch);
  }

  keep() {
    this.timer.cancel();
  }

  hideSoon() {
    this.timer.start(MenuCloseDelayMs);
  }

  hide() {
    this.keep();
    this.entered = false;
    if (this.open.value) this.open.set(undefined);
  }

  /** Whether the focus is in the open menu (opened from the keyboard: the pointer leaving does not close it). */
  hasFocus(): boolean {
    const active = deepActiveElement();
    return !!active && !!this.el?.contains(active);
  }
}

/**
 * A toolbar: `groups` of buttons, each a block (a surface), in a row or a column. One Tab stop: the arrows along it move
 * between its buttons (roving `tabindex`, across blocks). A button with a menu opens it on hover (a mouse that moved
 * there, not a bar that came under a resting one: input §1; it closes
 * `MenuCloseDelayMs` after the pointer leaves the button and the menu), on a tap (touch), and from the keyboard (the
 * arrows across the bar, Enter or Space on a button without its own action: at the first item). Esc closes it and the
 * focus goes back to the button. Tooltips (`data-tip`) need `installTooltips` on a root around it.
 */
export function Toolbar(props: ToolbarProps) {
  const orientation = props.orientation ?? 'horizontal';
  const side = props.menuSide ?? (orientation === 'horizontal' ? 'below' : 'right');
  const captions = props.captions ?? (orientation === 'horizontal' ? 'beside' : 'below');
  const menus = new ToolbarMenus();
  const ctx: ButtonContext = {
    menus,
    source: props.source,
    orientation,
    tipSide: side === 'above' ? 'top' : side === 'left' ? 'left' : 'bottom',
    awaySide: side === 'above' ? 'bottom' : side === 'below' ? 'top' : side === 'left' ? 'right' : 'left',
    items: new WeakMap(),
    pointer: 'mouse',
  };
  const root = (
    <div
      class={props.class ? `${classes.toolbar} ${props.class}` : classes.toolbar}
      role="toolbar"
      aria-orientation={orientation}
      aria-label={props['aria-label']}
      data-orientation={orientation}
      data-captions={captions}
      data-grouping={props.grouping ?? 'blocks'}
      data-elevated={props.elevated ? '' : undefined}
      onPointerDown={(e: PointerEvent) => {
        ctx.pointer = e.pointerType || 'mouse';
      }}
    >
      <For each={props.groups} by={(g) => g.id}>
        {(group) => (
          <div class={classes.group} role="group" aria-label={group.label}>
            {group.items.map((item) => (
              <ToolbarButton item={item} ctx={ctx} />
            ))}
          </div>
        )}
      </For>
      <Show when={menus.open}>
        {(open) => <ToolbarMenu open={open} menus={menus} side={side} source={props.source} />}
      </Show>
    </div>
  ) as HTMLElement;
  // One Tab stop (dom §7, `rovingFocus`): the focused button, else the last focused that still shows, else the first;
  // the arrows along the bar move between buttons (wrapping; Home, End; ← → swapped right to left), across its blocks.
  // A disabled button keeps its place (`aria-disabled`: its reason is read).
  rovingFocus(root, { items: '[data-toolbar-button]', axis: orientation });
  // Hover: two listeners for the whole bar (pointer over and out bubble), not two per button. A bar that came under a
  // resting pointer opens nothing until it moves (input §1).
  const rest = inputRest();
  on(root, 'pointerover', (e: PointerEvent) => {
    if (e.pointerType !== 'mouse') return;
    const target = e.target as Element;
    if (menus.el?.contains(target)) return menus.keep();
    const button = target.closest?.('[data-toolbar-button]') as HTMLElement | null;
    const made = button && ctx.items.get(button);
    if (!made?.item.menu || !button || made.reader.now()?.reason) return;
    rest.over(button, () => {
      if (!made.reader.now()?.reason) menus.show(made.item, button, false);
    });
  });
  on(root, 'pointerout', (e: PointerEvent) => {
    const open = menus.open.value;
    if (e.pointerType !== 'mouse' || !open) return;
    const to = e.relatedTarget as Node | null;
    if (to && (menus.el?.contains(to) || open.button.contains(to))) return;
    if (!menus.hasFocus()) menus.hideSoon();
  });
  // Paused (hidden): no menu stays open over it.
  onActive((active) => {
    if (!active) menus.hide();
  });
  return root;
}

/** What the buttons of one toolbar share. */
interface ButtonContext {
  readonly menus: ToolbarMenus;
  readonly source: ActionSource | undefined;
  readonly orientation: 'horizontal' | 'vertical';
  readonly tipSide: 'top' | 'bottom' | 'left';
  /** The side away from where menus open: a menu button's cut caption shows there, clear of its menu. */
  readonly awaySide: 'top' | 'bottom' | 'left' | 'right';
  /** Each button's item and its action read (the hover listener's lookup). */
  readonly items: WeakMap<Element, { readonly item: ToolbarItem; readonly reader: ActionReader }>;
  /** The last press's pointer type (`touch`: a tap opens a menu rather than running the button). */
  pointer: string;
}

function ToolbarButton(props: { item: ToolbarItem; ctx: ButtonContext }) {
  const { item, ctx } = props;
  const { menus } = ctx;
  const hasMenu = item.menu !== undefined;
  const reader = readAction(item, ctx.source);
  const greyed = () => !!reader.now()?.reason;
  const caption = isState(item.caption) ? (item.caption as ReadonlyState<string>) : undefined;
  // its caption: words as text, a key drawn as a hint (`data-key-hint`, styles §10), written as the caption changes
  const captionEl = item.caption
    ? ((<span class={classes.caption} aria-hidden="true" data-tip-part="" />) as HTMLElement)
    : undefined;
  const visible = isState(item.visible) ? (item.visible as ReadonlyState<boolean>) : undefined;
  const expanded = hasMenu ? menus.shown.key(item) : undefined;
  // The icon, replaced when its name changes.
  const slot = (<span class={classes.glyph} />) as HTMLElement;
  let shownIcon: IconRef | undefined;
  let icon: Element | undefined;
  // A press held on a button with an action and a menu opens the menu; the click that ends it then does not run.
  let held = false;
  const hold =
    hasMenu && runs(item)
      ? restartable(() => {
          held = true;
          menus.show(item, button, true, ctx.pointer !== 'mouse');
        })
      : undefined;
  const count = item.count;
  const countEl =
    count === undefined ? undefined : ((<span class={classes.count} aria-hidden="true" />) as HTMLElement);
  const badge = item.badge;
  const badgeSlot = badge
    ? ((<span class={classes.badge} data-toolbar-mark="" data-toolbar-badge="" aria-hidden="true" />) as HTMLElement)
    : undefined;
  let shownBadge: IconRef | undefined;
  // the corner mark, in the badge's place while it has none (a badge that is a state comes and goes)
  const mark = hasMenu
    ? ((<span class={classes.mark} data-toolbar-mark="" aria-hidden="true" />) as HTMLElement)
    : null;
  const button = (
    <button
      type="button"
      class={classes.button}
      tabIndex={-1}
      data-toolbar-button=""
      // its press is its own (held for its menu, its click its action): not the shared menu press (context-menu §3)
      data-own-press=""
      aria-haspopup={hasMenu ? 'menu' : undefined}
      onPointerDown={
        hold
          ? (e: PointerEvent) => {
              held = false;
              if (e.button === 0 && !greyed()) hold.start(MenuHoldMs);
            }
          : undefined
      }
      onPointerUp={hold ? () => hold.cancel() : undefined}
      onPointerLeave={hold ? () => hold.cancel() : undefined}
      onPointerCancel={hold ? () => hold.cancel() : undefined}
      onClick={(e: MouseEvent) => {
        const tap = ctx.pointer !== 'mouse';
        ctx.pointer = 'mouse';
        if (held) {
          held = false;
          return;
        }
        // greyed: no menu; an action's press says why where its source does (action §3)
        if (greyed()) return reader.press(button);
        const fromKeys = e.detail === 0;
        if (hasMenu) {
          // A press on the corner mark opens the menu, whatever the button's own action. The badge does so only where
          // there is no hover to open it (a tap, the keyboard: the branches below): under a mouse it is part of the
          // button, and a click on it runs the action (the author: "clicking the selection mode icon in the toolbar
          // doesn't always accept the click", the badge being a good part of the icon).
          const mark = (e.target as Element).closest?.('[data-toolbar-mark]');
          if (mark && !(mark.hasAttribute('data-toolbar-badge') && !tap && !fromKeys && runs(item))) {
            if (fromKeys) menus.show(item, button, true, tap && runs(item));
            else menus.press(item, button, tap && runs(item));
            return;
          }
          // A tap: no hover to show the menu, so the tap opens it (or closes it).
          if (tap && !fromKeys) {
            if (expanded!.value) menus.hide();
            else menus.show(item, button, true, runs(item));
            return;
          }
          // A button that only holds a menu opens it, the focus in it (a press as the keyboard: at its chosen row); a
          // second press closes it
          if (!runs(item)) return fromKeys ? menus.show(item, button, true) : menus.press(item, button);
        }
        menus.hide();
        reader.press(button);
      }}
      onKeyDown={
        hasMenu
          ? (e: KeyboardEvent) => {
              // Escape on the button with its menu open is the menu's (dismiss.ts).
              const opens =
                ctx.orientation === 'horizontal'
                  ? e.key === 'ArrowDown' || e.key === 'ArrowUp'
                  : e.key === 'ArrowRight' || e.key === 'ArrowLeft';
              if (!opens || greyed()) return;
              e.preventDefault();
              menus.show(item, button, true);
            }
          : undefined
      }
      onFocusOut={
        hasMenu
          ? (e: FocusEvent) => {
              const to = e.relatedTarget as Node | null;
              if (expanded!.value && !(to && menus.el?.contains(to))) menus.hideSoon();
            }
          : undefined
      }
    >
      {/* the badge on the icon's corner, so a caption beside or under the icon stays clear of it: one item */}
      <span class={classes.face}>
        {slot}
        {badgeSlot ?? null}
      </span>
      {captionEl ?? null}
      {countEl ?? null}
      {badgeSlot ? null : mark}
    </button>
  ) as HTMLButtonElement;
  ctx.items.set(button, { item, reader });
  const detach = item.attach?.(button);
  if (detach) onCleanup(detach);
  // What changes (its action, open menu, caption, count, shown): one watch for all; a button with none has none.
  const render = () => {
    const now = reader.now();
    const { visible: shows = true } = item;
    // no command of its name (action §2), or hidden
    setAttr(button, 'hidden', !now || !(visible ? visible.value : shows));
    if (!now) return;
    if (now.icon !== shownIcon) {
      shownIcon = now.icon;
      icon?.remove();
      icon = now.icon ? (Icon({ name: now.icon }) as Element) : undefined;
      if (icon) slot.prepend(icon);
    }
    const { reason } = now;
    const name = actionName(now);
    const keys = actionKeys(now);
    // its caption's words in its name; a key its shortcut, drawn as a hint, the name its action's (styles §10)
    const shown = caption ? caption.value : (item.caption as string | undefined);
    const named = captionName(name, shown);
    const n = count && (isState(count) ? count.value : (count as number));
    if (countEl) {
      countEl.textContent = n ? String(n) : '';
      setAttr(countEl, 'hidden', !n);
    }
    setAttr(button, 'aria-label', n ? `${named.name} (${n})` : named.name);
    setAttr(button, 'aria-keyshortcuts', keys?.aria ?? named.keys);
    if (captionEl) {
      const text = named.keys ? '' : (shown ?? '');
      // kept whole it wraps (styles §10)
      if (!item.captionWhole) writeCutText(captionEl, text);
      else if (captionEl.textContent !== text) captionEl.textContent = text;
      setAttr(captionEl, 'data-key-hint', named.keys ? shown : undefined);
      // while it has no words the button is a square one: no caption's padding, no gap before nothing
      setAttr(captionEl, 'hidden', !shown);
      setAttr(button, 'data-captioned', !!shown);
      setAttr(button, 'data-caption-whole', !!shown && !!item.captionWhole);
    }
    // A button with a menu shows the menu instead of a tooltip (both would open in the same spot); disabled, its reason.
    // Its caption, cut, still shows whole (`data-tip-overflow`, its own text while a part is cut), on the side away
    // from its menu (styles §10, cut text).
    const why = reason ?? now.failed;
    const tip = why ? `${name}: ${why}` : hasMenu ? undefined : actionTip(now);
    setAttr(button, 'data-tip', tip);
    setAttr(button, 'data-tip-overflow', tip === undefined && item.caption && !item.captionWhole ? '' : undefined);
    setAttr(button, 'data-tip-side', tip === undefined ? ctx.awaySide : ctx.tipSide);
    setAttr(button, 'aria-disabled', isInert(now) ? 'true' : undefined);
    // The reason, for assistive technology too (the tooltip is only seen).
    setAttr(button, 'aria-description', why);
    setAttr(button, 'data-failed', !!now.failed);
    setAttr(button, 'aria-pressed', now.on === undefined ? undefined : String(now.on));
    if (expanded) setAttr(button, 'aria-expanded', String(expanded.value));
    if (badgeSlot) {
      const b = isState(badge) ? (badge as ReadonlyState<IconRef | undefined>).value : (badge as IconRef);
      if (b !== shownBadge) {
        shownBadge = b;
        badgeSlot.replaceChildren(...(b ? [Icon({ name: b })] : []));
      }
      if (b) mark?.remove();
      else if (mark && !mark.parentNode) button.append(mark);
      setAttr(button, 'data-badged', !!b);
    }
  };
  const sources: WatchSource[] = [...reader.sources];
  if (expanded) sources.push(expanded);
  if (caption) sources.push(caption);
  if (visible) sources.push(visible);
  if (isState(count)) sources.push(count);
  if (isState(badge)) sources.push(badge as ReadonlyState<IconRef | undefined>);
  if (sources.length) watch(sources, render);
  else render();
  actionWorking(button, reader, { slot });
  return button;
}

/** The open menu of a toolbar: the one menu level (`menuLevels`, context-menu §1, §2) in a floating layer by its button. */
function ToolbarMenu(props: {
  open: OpenMenu;
  menus: ToolbarMenus;
  side: ToolbarMenuSide;
  source: ActionSource | undefined;
}) {
  const { open, menus } = props;
  const { item, button } = open;
  const rows = held(item.menu, [] as readonly MenuItem[]);
  // Opened by a tap on a button with its own action: that action first (the tap did not run it).
  const anchor = () => button;
  // Closed while it had the focus (Esc, a choice): the focus goes back to its button, not to the page.
  let hadFocus = false;
  const vertical = props.side === 'left' || props.side === 'right';
  let levels: MenuLevels | undefined;
  const el = (
    <div
      class={classes.menuRoot}
      onFocusIn={() => {
        hadFocus = true;
        menus.keep();
      }}
      onFocusOut={(e: FocusEvent) => {
        const to = e.relatedTarget as Node | null;
        if (!to || !(el.contains(to) || button.contains(to))) menus.hideSoon();
      }}
    >
      <Show when={rows}>
        {(list) => {
          // The shared level, its flyouts in this layer (the top layer, by its button): a choice or Tab closes the
          // menu, the focus back on the button; beside a vertical bar the arrow back closes it too.
          const own = menuLevels(open.touch ? withOwnAction(item, list, anchor) : list, {
            ...(props.source ? { source: props.source } : {}),
            label: button.getAttribute('aria-label') ?? '',
            hosted: true,
            openOnHover: true,
            mount: () => el,
            close: () => menus.hide(),
            tabTo: () => button,
            ...(vertical ? { back: () => menus.hide() } : {}),
          });
          levels = menus.levels = own;
          onCleanup(() => {
            if (menus.levels === own) menus.levels = undefined;
          });
          return own.el;
        }}
      </Show>
    </div>
  ) as HTMLElement;
  menus.el = el;
  const floating = (
    <Floating
      anchor={button}
      placement={props.side}
      gap={MenuGap}
      shift={vertical ? 0 : MenuPad}
      onGone={() => menus.hide()}
    >
      {el}
    </Floating>
  );
  // After the floating shows (its own microtask, queued as it was made): the focus into the menu.
  if (open.focus) queueMicrotask(() => levels?.focusStart());
  // A press outside it and its button, Escape (in it, on its button) or Tab closes it, the focus back on the button
  // (dismiss.ts); a flyout takes its own Escape first.
  dismissable({ layer: () => el, anchor: button, tab: true, close: () => menus.hide(), refocus: () => button });
  onCleanup(() => {
    if (menus.el === el) menus.el = undefined;
    if (!hadFocus) return;
    const now = deepActiveElement();
    if (!now || el.contains(now)) button.focus({ preventScroll: true });
  });
  return floating;
}
