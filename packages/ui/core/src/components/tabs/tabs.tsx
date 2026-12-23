/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type State } from '@molstar/core/reactive';
import {
  type Child,
  deepActiveElement,
  Kept,
  type MaybeReactive,
  observeResize,
  on,
  rovingFocus,
  Show,
  setAttr,
  uniqueId,
  watch,
} from '../../dom/index.js';
import { held, state } from '../../state.js';
import { type MenuItem, menuLevels } from '../context-menu/menu-level.js';
import { Icon, type IconRef } from '../icon/icon.js';
import { dismissable } from '../popover/dismiss.js';
import { selectLoader } from '../segmented/select-load.js';
import { Floating } from '../popover/floating.js';
import { overflowTabs, tabsFit } from './fit.js';
import { classes } from './_generated/tabs.module.css.js';

/** A tab of a strip. */
export interface TabItem {
  /** The tab's key: what `value` holds while it is selected, what `panel` is asked for. */
  id: string;
  /** Its name: the tab's text, or with `iconOnly` its accessible name and its tip. */
  label: string;
  icon?: IconRef;
  /** Not there now: it takes no place and moves no other tab; a selected one gives the selection away (tabs §1). */
  hidden?: MaybeReactive<boolean>;
  /** Not available now: greyed, reached by the arrows, never selected (a value naming it settles past it); a string says why (its tip). */
  disabled?: boolean | string;
}

/** The strip's words (the app's): its overflow button's name and tip, and why a tab in its menu that gives no reason is greyed. */
export const DefaultTabLabels = { more: 'More tabs', disabled: 'Not available now' } as const;

export type TabLabels = { readonly [K in keyof typeof DefaultTabLabels]: string };

export interface TabStripProps {
  tabs: readonly TabItem[];
  /** The selected tab's id: the caller's, written by a pick (tabs §1). */
  value: State<string>;
  /** Only the icons: each tab at its own width, its label its accessible name and its tip. */
  iconOnly?: boolean;
  /**
   * What the strip does when its tabs do not fit its width (tabs §1, Overflow): `menu` (default) the tabs that do not
   * fit behind a "More tabs" button, their order kept, the selected never among them; `select` the whole strip one
   * select.
   */
  overflow?: 'menu' | 'select';
  /** The panel of a tab: built the first time the tab is selected, then kept. */
  panel(id: string): Child;
  labels?: Partial<TabLabels>;
  /** The tab list's accessible name. */
  'aria-label'?: string;
  class?: string;
}

const sameFlags = (a: readonly boolean[], b: readonly boolean[]) =>
  a.length === b.length && a.every((v, i) => v === b[i]);

/**
 * A part's tabs (tabs §1): a tab list (WAI-ARIA's Tabs pattern) over one panel, the selected tab's. One Tab stop
 * (`rovingFocus`); ← → (swapped right to left), Home and End move the focus, Enter or Space selects (manual activation:
 * a panel may be heavy to build). A panel is built the first time its tab is selected and kept (`Kept`) after; the
 * others are never built. Tabs that do not fit the strip's width go behind a "More tabs" menu, or the strip turns into
 * one select (`overflow`).
 */
export function TabStrip(props: TabStripProps) {
  const { tabs, value } = props;
  const overflow = props.overflow ?? 'menu';
  const labels: TabLabels = { ...DefaultTabLabels, ...props.labels };
  const base = uniqueId('msui-tabs');
  const tabId = (i: number) => `${base}-tab-${i}`;
  const panelId = (i: number) => `${base}-panel-${i}`;
  const hidden = tabs.map((t) => held(t.hidden ?? false, false));
  const hiddenAll = derive(hidden, (...h: boolean[]) => h.map(Boolean), sameFlags);
  const shown = (i: number) => !hidden[i].value;
  const indexOf = (id: string) => tabs.findIndex((t) => t.id === id);
  const selected = () => {
    const i = indexOf(value.value);
    return i >= 0 && shown(i) ? i : -1;
  };

  // The tab the selection is (tabs §1): the value's when it names a shown tab not disabled, else the first such; none
  // such, the value's if shown (-1: none). What `settle` writes, and where the focus goes before it is written (a panel
  // hidden with the focus, as its tab hides, asks before the value is settled).
  const current = () => {
    const i = selected();
    if (i >= 0 && !tabs[i].disabled) return i;
    const first = tabs.findIndex((t, j) => shown(j) && !t.disabled);
    return first >= 0 ? first : i;
  };
  // A value that names no shown tab not disabled (its tab hidden or disabled, or no tab's): the first shown tab that is
  // not disabled, written to the caller's value. None such: the value stays.
  const settle = () => {
    const i = current();
    if (i >= 0 && tabs[i].id !== value.value) value.set(tabs[i].id);
  };
  settle();

  const buttons = tabs.map((t, i) => {
    const reason = typeof t.disabled === 'string' ? t.disabled : undefined;
    return (
      <button
        type="button"
        role="tab"
        id={tabId(i)}
        class={classes.tab}
        data-tab={t.id}
        aria-selected={derive(value, (v) => v === t.id)}
        aria-disabled={t.disabled ? 'true' : undefined}
        aria-label={props.iconOnly ? t.label : undefined}
        data-tip={reason ?? (props.iconOnly ? t.label : undefined)}
        hidden={hidden[i]}
        onClick={() => pick(i, false)}
      >
        {t.icon ? <Icon name={t.icon} /> : null}
        {props.iconOnly ? null : <span class={classes.label}>{t.label}</span>}
      </button>
    ) as HTMLButtonElement;
  });

  // The tab that last had the focus while it still may (a tab hidden or gone behind the menu with the focus: the focus
  // goes to the selected tab, never to the page).
  let focused: HTMLElement | undefined;
  const list = (
    <div
      class={classes.list}
      role="tablist"
      aria-label={props['aria-label']}
      onFocusIn={(e: FocusEvent) => {
        focused = (e.target as Element).closest<HTMLElement>('[role="tab"]') ?? undefined;
      }}
      onFocusOut={(e: FocusEvent) => {
        const to = e.relatedTarget as Node | null;
        if (to && list.contains(to)) return;
        // lost with its tab (hidden, gone behind the menu): kept, so the focus is given back; left for the page: cleared
        const from = e.target as HTMLElement;
        if (to || !(from.hidden || from.hasAttribute('data-overflow'))) focused = undefined;
      }}
    >
      {buttons}
    </div>
  ) as HTMLElement;

  const menuOpen = state(false);
  const more = (
    <button
      type="button"
      class={classes.more}
      aria-label={labels.more}
      data-tip={labels.more}
      aria-haspopup="menu"
      aria-expanded={menuOpen}
      hidden
      onClick={() => menuOpen.set(!menuOpen.value)}
    >
      <Icon name="chevrons-right" />
    </button>
  ) as HTMLButtonElement;

  // `select`: the select's options are the shown tabs; it is made again when they change (rare: a tab hidden).
  const narrow = state(false);
  const selectKey = derive([narrow, hiddenAll], (n: boolean, h: readonly boolean[]) =>
    n
      ? tabs
          .filter((_, i) => !h[i])
          .map((t) => t.id)
          .join('\n') || undefined
      : undefined,
  );
  const fallback = (
    <span class={classes.fallback}>
      <Show when={selectKey}>
        {() => {
          const loaded = selectLoader.module!;
          const reasons: Record<string, string> = {};
          for (const t of tabs) if (t.disabled) reasons[t.id] = typeof t.disabled === 'string' ? t.disabled : '';
          return (
            <loaded.Select
              options={tabs.filter((_, i) => shown(i)).map((t) => [t.id, t.label] as const)}
              value={value}
              onChange={(v) => value.set(v)}
              disabled={reasons}
              aria-label={props['aria-label']}
            />
          );
        }}
      </Show>
    </span>
  ) as HTMLElement;

  const bar = (
    <div class={classes.bar}>
      {list}
      {more}
      {overflow === 'select' ? fallback : null}
    </div>
  ) as HTMLElement;

  /** Where the focus goes for the selected tab: its tab, or the select that stands for the strip. */
  const selectedTarget = () =>
    narrow.value ? fallback.querySelector<HTMLElement>('button') : (buttons[current()] as HTMLElement | undefined);

  // The open menu closed under the person (a resize, a tab hidden or shown: its rows would be stale): returns whether
  // it held the focus, which `refocusMore` then gives to its button, or to the selected tab when the button went.
  const closeMore = () => {
    if (!menuOpen.value) return false;
    const inMenu = !!deepActiveElement()?.closest('[role="menu"]');
    menuOpen.set(false);
    return inMenu;
  };
  const refocusMore = () => (more.hidden ? selectedTarget() : more)?.focus();

  const pick = (i: number, focus: boolean) => {
    if (tabs[i].disabled || !shown(i)) return;
    value.set(tabs[i].id);
    // the strip fits again now (the selected tab out of the menu), so the tab is there to take the focus
    apply();
    if (focus) buttons[i].focus();
  };

  // The tabs behind the menu, in their order, as its rows.
  const moreItems = (): MenuItem[] =>
    tabs.flatMap((t, i) =>
      shown(i) && buttons[i].hasAttribute('data-overflow')
        ? [
            {
              id: t.id,
              label: t.label,
              icon: t.icon,
              reason: t.disabled === true ? labels.disabled : t.disabled || undefined,
              run: () => pick(i, true),
            },
          ]
        : [],
    );

  // Widths, measured once per resize (all the tabs laid out once), so a pick or a tab shown again fits from them.
  const widths = new Map<number, number>();
  let room = 0;
  let moreWidth = 0;
  const measure = () => {
    room = bar.clientWidth;
    if (!(room > 0)) return;
    // the rows of an open menu would be the tabs that went before
    const inMenu = closeMore();
    for (const b of buttons) b.removeAttribute('data-overflow');
    more.hidden = false;
    bar.removeAttribute('data-narrow');
    for (let i = 0; i < tabs.length; i++) if (shown(i)) widths.set(i, buttons[i].getBoundingClientRect().width);
    moreWidth = overflow === 'menu' ? more.getBoundingClientRect().width : 0;
    apply(true);
    if (inMenu) refocusMore();
  };

  /** The strip at its width (tabs §1, Overflow): from the widths measured, or measured first for a tab never seen. */
  const apply = (measured = false) => {
    if (!(room > 0)) return;
    const at = tabs.map((_, i) => i).filter(shown);
    if (!measured && at.some((i) => !widths.has(i))) return measure();
    const line = at.map((i) => widths.get(i) ?? 0);
    const had = deepActiveElement();
    if (overflow === 'select') {
      more.hidden = true;
      let n = !tabsFit(line, room);
      // the select's module loads on first need; until it is there the strip stays tabs (clipped to its width)
      if (n && !selectLoader.module) {
        selectLoader.load().then(
          () => bar.isConnected && apply(),
          () => {},
        );
        n = false;
      }
      const inList = !!had && list.contains(had);
      const inSelect = (!!had && fallback.contains(had)) || !!fallback.querySelector('[aria-expanded="true"]');
      setAttr(bar, 'data-narrow', n);
      if (n === narrow.value) return;
      narrow.set(n);
      // The hidden part held the focus: it goes to its counterpart (a tab's to the select's button, and back).
      if (n && inList) queueMicrotask(() => selectedTarget()?.focus());
      else if (!n && inSelect) queueMicrotask(() => selectedTarget()?.focus());
      return;
    }
    const out = overflowTabs(line, room, at.indexOf(selected()), moreWidth);
    for (const b of buttons) b.removeAttribute('data-overflow');
    at.forEach((i, k) => setAttr(buttons[i], 'data-overflow', out[k]));
    more.hidden = !out.some(Boolean);
    // a tab gone behind the menu with the focus: the focus to the selected tab
    if (had && had.hasAttribute('data-overflow')) selectedTarget()?.focus();
  };

  let was = hiddenAll.value;
  watch([value, hiddenAll], () => {
    const now = hiddenAll.value;
    const at = focused ? buttons.indexOf(focused as HTMLButtonElement) : -1;
    const lost = at >= 0 && now[at] && !was[at];
    const inMenu = now !== was && closeMore();
    was = now;
    settle();
    apply();
    if (inMenu) refocusMore();
    // a tab hidden with the focus (still on it, or lost with it): the focus to the selected tab
    const active = deepActiveElement();
    if (lost && (!active || active === focused)) selectedTarget()?.focus();
  });

  observeResize(bar, () => measure());
  const fonts = typeof document !== 'undefined' ? document.fonts : undefined;
  if (fonts) on(fonts, 'loadingdone', measure);
  rovingFocus(list, {
    items: '[role="tab"]:not([data-overflow])',
    axis: 'horizontal',
    preferred: (all) => all.find((t) => t.getAttribute('aria-selected') === 'true'),
    resetOnLeave: true,
    attributes: ['aria-selected', 'data-overflow'],
  });

  return (
    <div
      class={props.class ? `${classes.tabs} ${props.class}` : classes.tabs}
      data-icons={props.iconOnly ? '' : undefined}
    >
      {bar}
      <Show when={menuOpen}>
        {() => <MoreMenu anchor={more} items={moreItems()} label={labels.more} close={() => menuOpen.set(false)} />}
      </Show>
      <div class={classes.panels}>
        {tabs.map((t, i) => (
          <Kept
            when={derive([value, hidden[i]], (v: string, h: boolean) => v === t.id && !h)}
            returnFocus={selectedTarget}
          >
            {() => {
              buttons[i].setAttribute('aria-controls', panelId(i));
              return (
                <div role="tabpanel" id={panelId(i)} aria-labelledby={tabId(i)} tabIndex={0} class={classes.panel}>
                  {props.panel(t.id)}
                </div>
              );
            }}
          </Kept>
        ))}
      </div>
    </div>
  );
}

/**
 * The "More tabs" menu (tabs §1, Overflow): the one menu level (`menuLevels`) in a floating layer under its button, the
 * focus on its first row. A choice closes it (the choice puts the focus on its tab); Escape or Tab closes it, the focus
 * back on the button; a press outside closes it.
 */
function MoreMenu(props: { anchor: HTMLElement; items: readonly MenuItem[]; label: string; close(): void }) {
  const el = (<div class={classes.menu} />) as HTMLElement;
  const levels = menuLevels(props.items, {
    label: props.label,
    hosted: true,
    mount: () => el,
    close: props.close,
    tabTo: () => props.anchor,
  });
  el.append(levels.el);
  dismissable({ layer: () => el, anchor: props.anchor, tab: true, close: props.close, refocus: () => props.anchor });
  const floating = (
    <Floating anchor={props.anchor} align="end" onGone={props.close}>
      {el}
    </Floating>
  );
  // after the floating layer shows (its own microtask, queued as it was made)
  queueMicrotask(() => levels.focusStart());
  return floating;
}
