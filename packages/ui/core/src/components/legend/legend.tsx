/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { formatCount } from '@molstar/core/util/number';
import { isMenuKey } from '../../keys/keys.js';
import {
  type Child,
  DomHost,
  deepActiveElement,
  effect,
  For,
  type MaybeReactive,
  rovingFocus,
  Show,
} from '../../dom/index.js';
import { Button } from '../button/button.js';
import { menuPressActive } from '../context-menu/context-menu.js';
import { ScrollArea } from '../scroll-area/scroll-area.js';
import { Icon } from '../icon/icon.js';
import { paintToggles } from '../paint/paint.js';
import { classes } from './_generated/legend.module.css.js';
import { CutText } from '../cut-text/cut-text.js';

/** One entry of a legend: what a color means. */
export interface LegendItem {
  /** The entry's name to the legend's acting props (`shown`, `selected`, `toggle`, `select`, `menu`); default its label. */
  id?: string;
  label: string;
  /** A CSS color; `null` for "no color" (missing data), drawn as a quiet empty mark. */
  color: string | null;
  /**
   * The mark: a square (default), a dot, a line, a square's outline (a boundary, an unfilled class) or a hatched square
   * (a pattern: "not stated", a value no source gives).
   */
  glyph?: 'swatch' | 'dot' | 'line' | 'outline' | 'hatched';
  /**
   * How many of what the entry stands for (legend §1, Counts): a muted figure on the entry's trailing column, in the
   * short form ("24.5K"), the exact count ("24,512") in its tip and in the acting entry's name.
   */
  count?: number;
}

/** A continuous scale: the colors along it and what its two ends stand for. */
export interface LegendRamp {
  /** Colors at positions `t` in 0..1, in order. */
  stops: readonly { t: number; color: string }[];
  /** What the low and the high end mean (`0`, `100`, `Hydrophobic`, …). */
  lo: string;
  hi: string;
  caption?: string;
}

/** How an entry's menu was asked for, and the legend's word back when it closes (legend §1). */
export interface LegendMenuOpen {
  /** From the keyboard (the menu key, Shift+F10, a key's click on ⋯): the menu's first row takes the ring. */
  readonly keyboard: boolean;
  /**
   * Call when the menu closes, so the legend knows no menu of its is open (the focus is no sign: a menu may leave it in
   * the legend).
   */
  readonly onClose: () => void;
}

export interface LegendProps {
  /** A heading over the legend. */
  title?: MaybeReactive<string | undefined>;
  /** Under the title, folded with the entries: what the legend answers (a line, a choice of question). */
  header?: Child;
  items?: MaybeReactive<readonly LegendItem[]>;
  ramps?: MaybeReactive<readonly LegendRamp[]>;
  /**
   * Folded to its title (the title is a button that folds and unfolds it, `aria-expanded`). A host that keeps the fold
   * (per theme, across a rebuild) passes its own state; else the legend keeps one. Only a titled legend folds; its
   * title's chevron says which (right folded, down open), so a folded legend never reads as an empty one.
   */
  folded?: State<boolean>;
  /** The entries shown (by id); with `toggle`, an eye per entry at its end. */
  shown?: ReadonlyState<ReadonlySet<string>>;
  /**
   * Show or hide an entry (its eye, Space on it; a drag down the eyes, without `setShown`, calls it once for each entry
   * crossed that changes, at the release): the app's.
   */
  toggle?(id: string): void;
  /** Show or hide many entries in one step (a drag down the eyes, at the release: legend §1, Paint): the app's. */
  setShown?(ids: readonly string[], show: boolean): void;
  /** The selected entry (by id): its label bold in the accent. */
  selected?: ReadonlyState<string | undefined>;
  /** Select an entry (its label, a button; Enter on it): the app's. */
  select?(id: string): void;
  /**
   * Open an entry's menu on `anchor` (its ⋯ on hover, its right-click, the menu key, Shift+F10): the app's rows (a
   * route menu, `openRouteMenu`, or any menu). Return its close: the legend closes it when its entries change under it.
   */
  menu?(id: string, anchor: HTMLElement, open: LegendMenuOpen): (() => void) | undefined;
  class?: string;
}

function gradient(ramp: LegendRamp): string {
  const stops = ramp.stops.length > 0 ? ramp.stops : [{ t: 0, color: 'transparent' }];
  const parts = stops.map((s) => `${s.color} ${(Math.min(1, Math.max(0, s.t)) * 100).toFixed(1)}%`);
  return `linear-gradient(to right, ${parts.join(', ')})`;
}

const idOf = (item: LegendItem) => item.id ?? item.label;

/**
 * What the colors over the canvas mean: a swatch (or dot, or line) and a label per item, and for a continuous scale
 * a gradient with its low and high ends. Presentational and transparent: it takes its text color from where it sits, so
 * it reads over a light or a dark canvas. Reactive: items and ramps may be states or streams.
 *
 * It acts on what it lists when the app passes the props for it (legend §1): an eye per entry (`shown`, `toggle`), the
 * label a button that selects (`selected`, `select`), a ⋯ and a right-click for the entry's menu (`menu`). Its entries
 * are then one Tab stop (↑ ↓ Home End between them): Enter selects, Space shows or hides, the menu key and Shift+F10
 * open the menu. Without them each entry is a plain key.
 *
 * Aligned (styles §5): each mark sits in an icon slot, so every label starts in one column whatever its glyph; lines
 * are 12/16, and the marks and gaps on the 4px grid.
 */
export function Legend(props: LegendProps) {
  const folded = props.folded ?? new State(false);
  const open = derive(folded, (f) => !f);
  const items = props.items ?? [];
  const ramps = props.ramps ?? [];
  const eye = props.shown !== undefined && props.toggle !== undefined;
  const acts = eye || props.select !== undefined || props.menu !== undefined;
  // bounded and scrolling (legend §2): a legend that acts or has a header; a plain one is sized as its host says
  const bounded = acts || props.header !== undefined;
  let root: HTMLElement | undefined;

  // The entries as they are now, and the menu open on one of them (its entry's id and place, its close).
  let current: readonly LegendItem[] = [];
  let menuOpen: { id: string; at: number; close?: () => void } | undefined;
  const entryAt = (at: number) => root?.querySelectorAll<HTMLElement>('[data-legend-entry]')[at];

  const openMenu = (item: LegendItem, anchor: HTMLElement, keyboard: boolean) => {
    const id = idOf(item);
    const mine: { id: string; at: number; close?: () => void } = { id, at: current.indexOf(item) };
    menuOpen = mine;
    const close = props.menu?.(id, anchor, {
      keyboard,
      onClose: () => {
        if (menuOpen === mine) menuOpen = undefined;
      },
    });
    if (close) mine.close = close;
  };

  // Entries changing under an open menu close it, the focus to the entry in its place (dom §7): the same entry if it
  // stays, else the one now at its place, else the last, else the title (or the legend itself).
  // Ids are unique within a legend (legend §1): a repeated one (two entries with one label and no id) would select,
  // show and hide them as one; said once, the app's to fix by giving ids.
  let warned = false;
  const unique = (list: readonly LegendItem[]) => {
    if (warned) return;
    const seen = new Set<string>();
    for (const it of list) {
      const id = idOf(it);
      if (seen.has(id)) {
        warned = true;
        console.warn('Legend: entries share an id (give each an `id` where labels repeat); they act as one.', id);
        return;
      }
      seen.add(id);
    }
  };

  if (acts)
    effect(items, (list) => {
      unique(list);
      const was = current;
      current = list;
      if (!props.menu || !menuOpen || was === list) return;
      const m = menuOpen;
      menuOpen = undefined;
      // after the entries are drawn again (a binding deeper than this one)
      DomHost.queueMicrotask(() => {
        m.close?.();
        const doc = root?.ownerDocument;
        const active = doc && deepActiveElement(doc);
        if (!root || (active && active !== doc.body && active.isConnected)) return;
        const keep = current.findIndex((it) => idOf(it) === m.id);
        const at = keep >= 0 ? keep : Math.min(m.at, current.length - 1);
        const to =
          (at >= 0 ? entryAt(at) : undefined) ?? root.querySelector<HTMLElement>(`.${classes.title}`) ?? undefined;
        if (to) to.focus();
        else {
          root.tabIndex = -1;
          root.focus();
        }
      });
    });

  const keys = (item: LegendItem, e: KeyboardEvent) => {
    if (e.target !== e.currentTarget) return;
    const id = idOf(item);
    if (e.key === 'Enter' && props.select) {
      e.preventDefault();
      props.select(id);
    } else if (e.key === ' ' && eye) {
      e.preventDefault();
      props.toggle!(id);
    } else if (props.menu && isMenuKey(e)) {
      e.preventDefault();
      openMenu(item, e.currentTarget as HTMLElement, true);
    }
  };

  const entry = (item: LegendItem) => {
    const id = idOf(item);
    const count =
      item.count === undefined ? null : (
        <span class={classes.count} data-tip={formatCount(item.count)}>
          {formatCount(item.count, { style: 'short' })}
        </span>
      );
    // the color on the slot, inherited by the mark, so a hidden entry's rule can set the mark's own (legend §1)
    const mark = (
      <span class={classes.slot} aria-hidden="true" style={{ '--msui-legend-color': item.color ?? undefined }}>
        <span
          class={`${classes.mark} ${classes[item.glyph ?? 'swatch']}`}
          classList={{ [classes.none]: item.color === null }}
        />
      </span>
    );
    if (!acts)
      return (
        <div class={classes.item} data-counted={count ? '' : undefined}>
          {mark}
          <CutText text={item.label} class={classes.label} />
          {count}
        </div>
      );
    const selected = props.selected ? derive(props.selected, (s) => s === id) : undefined;
    const hidden = eye ? derive(props.shown!, (s) => !s.has(id)) : undefined;
    return (
      <div
        class={`${classes.item} ${classes.acting}`}
        role="group"
        aria-label={item.count === undefined ? item.label : `${item.label}, ${formatCount(item.count)}`}
        aria-current={selected ? derive(selected, (s) => (s ? 'true' : undefined)) : undefined}
        data-legend-entry=""
        data-legend-id={id}
        data-legend-hidden={hidden ? derive(hidden, (h) => (h ? '' : undefined)) : undefined}
        onKeyDown={(e: KeyboardEvent) => keys(item, e)}
        onFocusIn={(e: FocusEvent) => {
          // a control inside focused (by a press: they are out of the Tab order) gives the focus to its entry, so the
          // entry's keys hold wherever the focus is in it (Space shows or hides, not a press on the label; the arrows)
          const el = e.currentTarget as HTMLElement;
          if (e.target !== el) el.focus({ preventScroll: true });
        }}
        onContextMenu={
          props.menu
            ? (e: MouseEvent) => {
                e.preventDefault();
                openMenu(item, e.currentTarget as HTMLElement, false);
              }
            : undefined
        }
      >
        {mark}
        {props.select ? (
          <button
            type="button"
            class={`${classes.label} ${classes.pick}`}
            data-tip-overflow=""
            onClick={() => props.select!(id)}
          >
            <CutText text={item.label} part />
          </button>
        ) : (
          <CutText text={item.label} class={classes.label} />
        )}
        {count}
        {props.menu
          ? (() => {
              const more = (
                <Button
                  variant="ghost"
                  size="xs"
                  class={classes.more}
                  title={`More for ${item.label}`}
                  icon={<Icon name="ellipsis" />}
                  onClick={(e: MouseEvent) => {
                    e.stopPropagation();
                    // a key's click rings the first row; a press's (its click run at once, `installMenuPress`) is
                    // the pointer's, though its detail is 0 too
                    openMenu(item, e.currentTarget as HTMLElement, e.detail === 0 && !menuPressActive());
                  }}
                />
              ) as HTMLElement;
              more.setAttribute('aria-haspopup', 'menu');
              return more;
            })()
          : null}
        {eye ? (
          <Button
            variant="ghost"
            size="xs"
            class={classes.eye}
            // one name, shown or hidden: `aria-pressed` says which (legend §1)
            title={`Visibility of ${item.label}`}
            pressed={derive(hidden!, (h) => !h)}
            data-eye=""
            rowState={hidden}
            icon={
              <Show when={hidden!} fallback={() => <Icon name="eye" />}>
                {() => <Icon name="eye-off" />}
              </Show>
            }
            onClick={() => props.toggle!(id)}
          />
        ) : null}
      </div>
    );
  };

  const content = (
    <>
      <Show when={props.title}>
        {(title) => (
          <button
            type="button"
            class={classes.title}
            aria-expanded={derive(open, (o) => String(o))}
            onClick={() => folded.set(!folded.value)}
          >
            <CutText text={title} />
            {/* the fold's mark: a folded legend reads as one, not as an empty card */}
            <Icon name="chevron-right" class={classes.fold} />
          </button>
        )}
      </Show>
      {props.header !== undefined ? (
        // made once and kept (a node drawn again would be empty), hidden while folded
        <div class={classes.header} hidden={folded}>
          {props.header}
        </div>
      ) : null}
      <Show when={open}>
        {() => (
          <>
            <For each={items}>{entry}</For>
            <For each={ramps}>
              {(ramp) => (
                <div class={classes.ramp}>
                  {ramp.caption ? <span class={classes.caption}>{ramp.caption}</span> : null}
                  <span
                    class={classes.bar}
                    style={{ background: gradient(ramp) }}
                    role="img"
                    aria-label={`${ramp.lo} to ${ramp.hi}`}
                  />
                  <span class={classes.ends}>
                    <span>{ramp.lo}</span>
                    <span>{ramp.hi}</span>
                  </span>
                </div>
              )}
            </For>
          </>
        )}
      </Show>
    </>
  );
  return (
    <div
      class={[classes.legend, bounded ? classes.acts : '', props.class ?? ''].filter(Boolean).join(' ')}
      role="group"
      aria-label="Legend"
      data-folded={derive(folded, (f) => (f ? '' : undefined))}
      ref={(el: HTMLElement) => {
        root = el;
        if (!acts) return;
        // the eyes painted by a drag down their column (legend §1, paint §1): each entry crossed set to the pressed one's
        // new value at the release, in one call (`setShown`), else one toggle an entry that changes
        if (eye)
          paintToggles(el, {
            cell: '[data-eye]',
            keyOf: (cell) => cell.closest<HTMLElement>('[data-legend-entry]')?.dataset.legendId,
            valueOf: (id) => props.shown!.value.has(id),
            set: (ids, on) => {
              if (props.setShown) props.setShown(ids, on);
              else for (const id of ids) if (props.shown!.value.has(id) !== on) props.toggle!(id);
            },
            labels: { painted: (n, on) => `${on ? 'Shown' : 'Hidden'}: ${n}` },
          });
        // the entries one Tab stop (dom §7); their controls out of the Tab order, reached by the entry's keys
        rovingFocus(el, {
          items: '[data-legend-entry]',
          axis: 'vertical',
          wrap: false,
          itemControls: 'out',
          keepFocus: true,
        });
      }}
    >
      {bounded ? (
        <ScrollArea class={classes.scroll} contentClass={classes.scrolled} gutter>
          {content}
        </ScrollArea>
      ) : (
        content
      )}
    </div>
  );
}
