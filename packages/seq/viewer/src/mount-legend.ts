/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { colorHex } from '@molstar/seq-core/theme/index';
import {
  type LegendChannels,
  LegendChannelsModes,
  type LegendRow,
  type LegendSelection,
  channelsRow,
  highlightColorOf,
  legendRows,
} from './legends.js';
import { layerMenuAll } from './layers-menu.js';

export type { LegendChannels };

/** The channels the row names before "+n": it is one line, so its height holds whatever the channels or the text size. */
const MaxChannelsShown = 2;
import type { SeqViewer } from './viewer.js';

// The `Legend` part (_spec/README.md "Legends"): a part the host places (beside a track header, in a panel, in a Mol*
// host's legend control), never drawn on the canvas. A legend a group: its title, its eye, its entries (a listbox of
// options alone) and its "+n"; the legends' listboxes share one tab stop and a roving focus: arrows move between entries
// (across legends too), Enter or Space selects a value's items (as a click), Cmd/Ctrl+Enter toggles them, focus hovers
// them; the hovered item's entry is outlined; the active highlight channels are rows with a clear. Thin over the
// DOM-free rows (`legendRows`), which the headless twin reads. Everything it adds is taken away by the function it
// returns.

export interface LegendPartOptions extends LegendSelection {
  /**
   * `full` (the default): a group a legend, its entries labelled. `compact`: one line a legend, its title then its
   * swatches unlabelled (each named for the accessible name and on hover), a ramp a short bar with its domain's ends,
   * steps joined cells, a "+n" button past `maxItems` (it opens the full list in place); the same entries, focus and gestures.
   */
  readonly form?: 'full' | 'compact';
  /** `vertical` (the default): the legends stacked. `horizontal`: in a row, wrapping (a band under the canvas). */
  readonly orient?: 'vertical' | 'horizontal';
  /**
   * The highlight channels' row (_spec/README.md "Legends"): `reserve` (the default) holds its height whenever the part
   * is mounted, empty with no channel, so a highlight moves nothing below; `collapse` has the row only while a channel
   * is active.
   */
  readonly channels?: LegendChannels;
  /**
   * A legend's eye (_spec/README.md "Legends", A layer's eye): a button after its title hiding or showing its layer
   * (`layer.hide`, `layer.show`), a menu of its layers on a legend over several; true by default. `false` drops it (a
   * figure's legend, printed, where the button is chrome).
   */
  readonly layers?: boolean;
}

/** The eyes' chunk (`legend-eye-dom.ts`: `@molstar/ui`'s button, its tooltip, the DOM runtime), loaded on first use. */
type EyeChunk = typeof import('./legend-eye-dom.js');
let eyeChunk: EyeChunk | undefined;
let eyeLoading: Promise<EyeChunk> | undefined;
/** @internal The eyes' chunk, landed (a test awaits it before its gestures). */
export const loadLegendEyes = (): Promise<EyeChunk> =>
  (eyeLoading ??= import('./legend-eye-dom.js').then((m) => (eyeChunk = m)));

/** What an entry's click does, said in its tooltip and its accessible description (themes design, Legends). */
export function entryHint(eye: boolean): string {
  return eye ? 'Click to highlight · the eye hides the layer' : 'Click to highlight';
}

/** A hidden layer's row: its title and swatches dimmed (_spec/README.md "Legends", a layer's row keeps its place). */
const HiddenOpacity = '0.45';

let mounts = 0;

/** An open legend's height: its list scrolls past it. */
const OpenMaxHeight = '14em';

/** Mounts the legends of a viewer into `element` (`ToolbarMount`'s shape with options). */
export function mountLegend(element: HTMLElement, viewer: SeqViewer, options: LegendPartOptions = {}): () => void {
  const channels = options.channels ?? 'reserve';
  if (!LegendChannelsModes.includes(channels))
    throw new RangeError(`legend part: channels must be one of ${LegendChannelsModes.join(', ')}, not "${channels}"`);
  const compact = options.form === 'compact';
  const eyes = options.layers !== false;
  const horizontal = options.orient === 'horizontal';
  if (options.form !== undefined && !['full', 'compact'].includes(options.form))
    throw new RangeError(`legend part: form must be full or compact, not "${options.form}"`);
  if (options.orient !== undefined && !['vertical', 'horizontal'].includes(options.orient))
    throw new RangeError(`legend part: orient must be vertical or horizontal, not "${options.orient}"`);
  const doc = element.ownerDocument;
  // the part's root holds the legends and the channels row; a legend's buttons (its eye, its "+n") are in its group
  // beside its listbox, never in it (a listbox holds options and groups of options alone: axe's
  // `aria-required-children`)
  const root = doc.createElement('div');
  root.className = 'seq-legend';
  root.style.cssText =
    'font: 12px var(--msui-font-sans, sans-serif); color: var(--msui-text, inherit); display: flex; flex-direction: column; align-items: flex-start; gap: 12px; padding: 12px 0 0;';
  // the legends, a group each (no role of its own: the listboxes are inside the groups)
  const host = doc.createElement('div');
  host.style.cssText = horizontal
    ? 'display: flex; flex-flow: row wrap; align-items: flex-start; gap: 8px 24px;'
    : 'display: flex; flex-direction: column; align-items: flex-start; gap: 12px;';
  host.dataset.form = compact ? 'compact' : 'full';
  host.dataset.orient = horizontal ? 'horizontal' : 'vertical';
  const channelsEl = doc.createElement('div');
  root.append(host);
  element.append(root);
  // the eye's tooltip (its name, as the toolbar's buttons say theirs), once the eyes' chunk has landed
  let untips: (() => void) | undefined;
  let retired = false;
  /** The eyes' scopes, ended on each draw. */
  let eyeScopes: (() => void)[] = [];
  let closeMenu: (() => void) | undefined;
  /**
   * A row's eye: one layer, a button hiding or showing it; several, a button opening a menu of them, each checked while
   * shown (the track header's Layers menu's shape). Every one a patch, one undo step (`layer.hide`, `layer.show`).
   */
  const eyeOf = (row: LegendRow): HTMLElement => {
    const holder = doc.createElement('span');
    holder.dataset.legendEye = row.id;
    // its room held while the chunk loads (the button's 20 px), so the title never moves when it lands
    holder.style.cssText = 'display: inline-flex; min-width: 20px; margin: -4px 0;';
    const one = row.layers.length === 1 ? row.layers[0] : undefined;
    // one layer: a toggle of one name, pressed while shown (`aria-pressed` the state: ui's styles §10, an eye)
    const title = one ? `Visibility of ${one.name}` : `Layers of ${row.title}`;
    const toggle = (l: { address: string; hidden: boolean }) =>
      void viewer.execute(l.hidden ? 'layer.show' : 'layer.hide', { address: l.address });
    const open = (button: HTMLElement) => {
      closeMenu?.();
      const r = button.getBoundingClientRect();
      // the menu's own chunk (`@molstar/ui`'s context menu), loaded the first time a legend over several layers opens it
      void import('@molstar/ui/components/context-menu/context-menu').then((m) => {
        if (!button.isConnected) return;
        // in the part's own element, inside the host's `@molstar/ui` root as the header's menu is in the canvas's: on
        // `doc.body` it was outside the root's reset and tokens, and its rows drew as the browser's buttons
        closeMenu = m.openContextMenu(
          element,
          { x: r.left, y: r.bottom },
          [
            ...row.layers.map((l) => ({
              id: l.address,
              label: l.name,
              icon: l.hidden ? ('eye-off' as const) : ('eye' as const),
              checked: !l.hidden,
              run: () => toggle(l),
            })),
            // as the track header's Layers menu ends: one patch each, over the layers listed. These are the row's layers,
            // the track's own: the header's "Show every layer (n hidden)" chip also covers `:` sub-addresses (partner
            // layers), so the two may differ
            ...layerMenuAll(row.layers).map(({ label, command, args, disabled }, i) => ({
              id: `all:${command}`,
              label,
              ...(disabled ? { disabled } : {}),
              ...(i === 0 ? { separated: true } : {}),
              run: () => void viewer.execute(command, args),
            })),
          ],
          () => {
            closeMenu = undefined;
          },
        );
      });
    };
    // drawn again once the chunk lands (the first draw holds the room only)
    if (eyeChunk)
      eyeScopes.push(
        eyeChunk.renderEye(holder, {
          title,
          off: row.hidden || one?.hidden === true,
          menu: !one,
          ...(one ? { pressed: !one.hidden } : {}),
          onClick: (button) => (one ? toggle(one) : open(button)),
        }),
      );
    return holder;
  };
  let focus = 0;
  // the focused entry's name, said to a screen reader through `aria-activedescendant` and, in the compact form (where
  // the labels are not text), shown beside the groups while the part has the focus
  const idBase = `seq-legend-${++mounts}`;
  const nameEl = doc.createElement('div');
  nameEl.setAttribute('aria-hidden', 'true');
  nameEl.dataset.focusName = '';
  nameEl.style.cssText = 'font-size: 11px; min-height: 1.4em; color: var(--msui-text-muted, gray);';
  if (compact) root.append(nameEl);
  /** The listbox an entry is in (its parent). */
  const listOf = (it: HTMLElement | undefined) => it?.parentElement ?? undefined;
  /** Whether the focus is in one of the legends' listboxes. */
  const listFocused = () => lists.includes(doc.activeElement as HTMLElement);
  // one tab stop: the listbox holding the focused entry (0), the others −1; its active descendant the entry
  const syncFocus = () => {
    const it = items[focus];
    const at = listOf(it);
    for (const l of lists) {
      l.tabIndex = l === at ? 0 : -1;
      if (l === at) l.setAttribute('aria-activedescendant', it!.id);
      else l.removeAttribute('aria-activedescendant');
    }
    nameEl.textContent = compact && it && doc.activeElement === at ? (it.getAttribute('aria-label') ?? '') : '';
  };
  let items: HTMLElement[] = [];
  /** The legends' listboxes, in order (made again on every draw). */
  let lists: HTMLElement[] = [];
  /** A draw is replacing the listboxes: a focus leaving the removed one is no leaving of the part. */
  let redrawing = false;
  /** What each entry's element hovers (its layer and value); the elements are made again on every draw. */
  const targets = new WeakMap<HTMLElement, { address: string; entry: string }>();

  /** What the highlight rows show: the channels, their styles and colors (a channel's place changes none of it). */
  const highlightKey = () =>
    viewer.highlight.names.value
      .map((n) => {
        const h = viewer.highlight.get(n);
        return `${n}|${h?.style ?? 'tint'}|${highlightColorOf(viewer, n, h?.color)}|${h?.label ?? ''}`;
      })
      .join('\n');
  let shownKey = '';

  const draw = () => {
    // a Clear button that has the focus keeps it across the redraw (its channel's new button, else the part itself)
    const active = doc.activeElement;
    const focusedClear = active instanceof HTMLElement && root.contains(active) ? active.dataset.clear : undefined;
    const focusedMore = active instanceof HTMLElement && host.contains(active) ? active.dataset.legendMore : undefined;
    const focusedEye =
      active instanceof HTMLElement && host.contains(active)
        ? active.closest<HTMLElement>('[data-legend-eye]')?.dataset.legendEye
        : undefined;
    const focusedList = listFocused();
    redrawing = true;
    shownKey = highlightKey();
    for (const end of eyeScopes) end();
    eyeScopes = [];
    host.replaceChildren();
    items = [];
    lists = [];
    const rows = legendRows(viewer, options);
    for (const row of rows) {
      const group = doc.createElement('div');
      group.setAttribute('role', 'group');
      group.setAttribute('aria-label', row.title);
      // an open legend wraps and is bounded (a legend over hundreds of values scrolls, never the whole page)
      const nowrap = compact && !horizontal && !row.open;
      // a run of text: the title, the eye, the listbox's entries and the "+n" wrap as one line (the listbox an inline
      // box, focusable, its options atomic inlines: a flex listbox would wrap as one block under the title); a cell's
      // margin the run's gap
      group.style.cssText = `display: block; max-width: 100%; white-space: ${nowrap ? 'nowrap' : 'normal'};${nowrap ? ' overflow: hidden;' : ''}${row.open ? ` max-height: ${OpenMaxHeight}; overflow-y: auto;` : ''}`;
      const cell = `display: inline-flex; vertical-align: middle; margin: ${compact ? '0 2px 0 0' : '2px 8px 2px 0'};`;
      group.dataset.open = String(row.open);
      if (row.hidden) group.dataset.hidden = 'true';
      const dim = row.hidden ? ` opacity: ${HiddenOpacity};` : '';
      const title = doc.createElement('span');
      title.textContent = row.title + (row.note ? ` (${row.note})` : '');
      // a group's title: muted, 600, 11 px (_spec/README.md "Legends")
      title.style.cssText = `${cell} color: var(--msui-text-muted, gray); font-weight: 600; font-size: 11px;${compact ? ' margin-right: 8px;' : ''}${dim}`;
      group.append(title);
      if (eyes && row.layers.length) {
        const eye = eyeOf(row);
        eye.style.verticalAlign = 'middle';
        eye.style.marginRight = compact ? '2px' : '8px';
        group.append(eye);
      }
      // the entries: a listbox of options alone, named by the legend's title; none, no listbox (an empty one is
      // missing its options)
      const list = doc.createElement('div');
      list.setAttribute('role', 'listbox');
      list.setAttribute('aria-label', row.title);
      list.tabIndex = -1;
      list.style.cssText = 'display: inline;';
      if (row.entries.length) {
        lists.push(list);
        group.append(list);
      }
      const largest = Math.max(1e-9, ...row.entries.map((x) => x.size ?? 0));
      for (const e of row.entries) {
        const item = doc.createElement('span');
        item.setAttribute('role', 'option');
        item.id = `${idBase}-${items.length}`;
        item.setAttribute('aria-label', e.name);
        item.dataset.legend = row.key;
        // an entry with an action alone is a target (its items lit, selected): a swatch alone keeps the default cursor
        if (e.action && e.value !== undefined) item.dataset.value = e.value;
        // the compact form: the label on hover and in the name, never as text (a ramp's ends aside)
        // an entry with an action says what its click does (the eye hides: the click highlights), as its tooltip and
        // its accessible description; a compact entry's tooltip is its name first
        const hint = e.action && e.value !== undefined && !row.hidden ? entryHint(eyes && row.layers.length > 0) : '';
        if (hint) item.setAttribute('aria-description', hint);
        if (compact) item.title = hint ? `${e.name}\n${hint}` : e.name;
        else if (hint) item.title = hint;
        // a hidden layer's entries: no action, and the pointer says so
        item.style.cssText = `${cell} align-items: center; gap: 4px; cursor: ${row.hidden ? 'not-allowed' : e.action ? 'pointer' : 'default'}; border-radius: 3px; padding: 0 2px;${e.hovered ? ' outline: 2px solid var(--msui-accent, currentColor);' : ''}${dim}`;
        if (row.hidden) item.setAttribute('aria-disabled', 'true');
        const swatch = doc.createElement('span');
        // the swatches match the canvas: never forced (forced colors keep data colors)
        // a size key's mark is a circle, its size relative to the row's largest (14 px across, in a 14 px cell): the
        // channel's range is in the layer's own units (a factor, a radius), so the key shows the ratio
        const dot = e.size === undefined ? 0 : Math.max(3, Math.round((14 * e.size) / largest));
        swatch.style.cssText = `forced-color-adjust: none; display: inline-block; width: ${dot || (e.ramp ? (compact ? 40 : 64) : 10)}px; height: ${dot || 10}px; ${dot ? `margin: ${(14 - dot) / 2}px 2px; border-radius: 50%; background: var(--msui-text-muted, gray)` : `background: ${e.ramp ? `linear-gradient(to right, ${e.ramp.map((c) => colorHex(c)).join(', ')})` : e.color !== undefined ? colorHex(e.color) : 'transparent'}`};`;
        if (!compact) item.append(swatch, doc.createTextNode(e.label));
        else if (e.ends) item.append(doc.createTextNode(e.ends[0]), swatch, doc.createTextNode(e.ends[1]));
        else item.append(swatch);
        if (e.action && e.value !== undefined) {
          const value = e.value;
          item.addEventListener(
            'click',
            (ev) =>
              void viewer.execute('legend.select', {
                address: row.layer,
                entry: value,
                toggle: ev.metaKey || ev.ctrlKey,
              }),
          );
          // hovered by the part's own listeners (below): an entry is replaced when the rows redraw under the pointer, and a
          // removed node never fires its `pointerleave`
          targets.set(item, { address: row.layer, entry: value });
        }
        // a step's cells join: no gap
        if (compact && e.step) item.style.cssText += 'padding: 0; margin-right: 0;';
        items.push(item);
        list.append(item);
      }
      if (row.beyond) {
        const rest = doc.createElement('span');
        rest.dataset.beyond = String(row.beyond);
        rest.textContent = `${row.beyond} more not shown`;
        rest.style.cssText = `${cell} color: var(--msui-text-muted, gray); font-size: 11px;`;
        group.append(rest);
      }
      if (row.more || row.open) {
        // "+n" opens the legend's full list in place, "Show fewer" closes it (the session's state, per legend)
        const more = doc.createElement('button');
        more.type = 'button';
        more.dataset.legendMore = row.id;
        more.setAttribute('aria-expanded', String(row.open));
        const label = row.open ? 'Show fewer' : `Show ${row.more} more`;
        // the accessible name starts with the visible text (WCAG 2.5.3)
        more.setAttribute(
          'aria-label',
          `${row.open ? 'Show fewer' : `+${row.more}, show ${row.more} more`}: ${row.title}`,
        );
        more.title = label;
        more.textContent = row.open ? 'Show fewer' : `+${row.more}`;
        more.style.cssText = `${cell} font: inherit; color: inherit; background: none; border: 0; padding: 0 2px; cursor: pointer; text-decoration: underline dotted;`;
        more.addEventListener('click', () => viewer.legends.setOpen(row.id, !row.open));
        group.append(more);
      }
      host.append(group);
    }
    // the active highlight channels: their color (as the canvas draws it, by the channel's style) and a clear
    const names = viewer.highlight.names.value;
    const slot = channelsRow(channels, names.length);
    channelsEl.replaceChildren();
    channelsEl.dataset.channels = channels;
    // one line whatever the channels or the text size: the first `MaxChannelsShown`, the rest a "+n" chip; under `reserve`
    // with none, a hidden copy of a channel's row holds the line's real height
    channelsEl.style.cssText =
      'display: flex; flex-wrap: nowrap; align-items: center; gap: 12px; overflow: hidden; white-space: nowrap; max-width: 100%;';
    const channelItem = (h: string, hidden: boolean) => {
      const style = viewer.highlight.get(h)?.style ?? 'tint';
      const row = doc.createElement('span');
      row.style.cssText = 'display: inline-flex; align-items: center; gap: 4px;';
      if (hidden) {
        row.setAttribute('aria-hidden', 'true');
        row.style.visibility = 'hidden';
      } else row.dataset.highlight = h;
      const color = colorHex(highlightColorOf(viewer, h, viewer.highlight.get(h)?.color));
      const swatch = doc.createElement('span');
      swatch.setAttribute('aria-hidden', 'true');
      swatch.dataset.style = style;
      swatch.dataset.color = color;
      swatch.style.cssText = `forced-color-adjust: none; display: inline-block; width: 14px; height: 10px; box-sizing: border-box; ${
        style === 'outline'
          ? `border: 1px solid ${color};`
          : style === 'band'
            ? `border-bottom: 3px solid ${color};`
            : `background: ${color}; opacity: 0.5;`
      }`;
      // its display name when it has one, else its channel name
      const label = viewer.highlight.get(h)?.label;
      row.append(swatch, doc.createTextNode(`${label ?? `Highlight: ${h}`} `));
      const clear = doc.createElement('button');
      clear.type = 'button';
      clear.textContent = 'Clear';
      if (hidden) clear.tabIndex = -1;
      else {
        clear.setAttribute('aria-label', `Clear the ${label ?? h} highlight`);
        clear.dataset.clear = h;
        clear.addEventListener('click', () => void viewer.execute('highlight.clear', { channel: h }));
      }
      row.append(clear);
      return row;
    };
    if (slot.present) {
      if (names.length) {
        for (const h of names.slice(0, MaxChannelsShown)) channelsEl.append(channelItem(h, false));
        if (names.length > MaxChannelsShown) {
          const more = doc.createElement('span');
          more.dataset.more = String(names.length - MaxChannelsShown);
          more.textContent = `+${names.length - MaxChannelsShown}`;
          more.title = names
            .slice(MaxChannelsShown)
            .map((n) => viewer.highlight.get(n)?.label ?? n)
            .join(', ');
          channelsEl.append(more);
        }
      } else channelsEl.append(channelItem('legend', true));
      if (channelsEl.parentNode !== root) root.append(channelsEl);
    } else channelsEl.remove();
    /** The part's tab stop among the legends (the listbox of the focused entry), where a removed button's focus goes. */
    const stop = () => listOf(items[Math.min(focus, items.length - 1)]) ?? lists[0];
    if (focusedEye !== undefined)
      (
        [...host.querySelectorAll<HTMLElement>('[data-legend-eye] button')].find(
          (b) => b.closest<HTMLElement>('[data-legend-eye]')!.dataset.legendEye === focusedEye,
        ) ?? stop()
      )?.focus();
    if (focusedMore !== undefined)
      (
        [...host.querySelectorAll<HTMLElement>('button[data-legend-more]')].find(
          (b) => b.dataset.legendMore === focusedMore,
        ) ?? stop()
      )?.focus();
    if (focusedClear !== undefined) {
      const again = [...root.querySelectorAll<HTMLElement>('button[data-clear]')].find(
        (b) => b.dataset.clear === focusedClear,
      );
      (again ?? stop())?.focus();
    }
    focus = Math.min(focus, Math.max(0, items.length - 1));
    items.forEach((it, i) => it.setAttribute('aria-selected', String(i === focus)));
    syncFocus();
    // the focus in a listbox the draw replaced: the one holding the focused entry now
    if (focusedList) listOf(items[focus])?.focus();
    redrawing = false;
    syncFocus();
  };

  const entryAt = (i: number) => items[i];
  const onKey = (ev: KeyboardEvent) => {
    // a "+n" button has its own keys (Enter, Space: a click)
    if (ev.target instanceof HTMLButtonElement) return;
    if (!items.length) return;
    const it = entryAt(focus);
    if (ev.key === 'ArrowRight' || ev.key === 'ArrowDown') focus = Math.min(items.length - 1, focus + 1);
    else if (ev.key === 'ArrowLeft' || ev.key === 'ArrowUp') focus = Math.max(0, focus - 1);
    else if ((ev.key === 'Enter' || ev.key === ' ') && it?.dataset.value !== undefined) {
      const row = legendRows(viewer, options).find((r) => r.key === it.dataset.legend);
      void viewer.execute('legend.select', {
        address: row?.layer,
        entry: it.dataset.value,
        toggle: ev.key === 'Enter' && (ev.metaKey || ev.ctrlKey),
      });
    } else return;
    ev.preventDefault();
    items.forEach((x, i) => x.setAttribute('aria-selected', String(i === focus)));
    // past a legend's end: its next listbox takes the focus (the one tab stop moves with it)
    const moved = listOf(items[focus]);
    const was = listFocused();
    syncFocus();
    if (was && moved && doc.activeElement !== moved) {
      redrawing = true;
      moved.focus();
      redrawing = false;
      syncFocus();
    }
    // focus on an entry hovers its items, as the pointer does
    const f = entryAt(focus);
    const row = f && legendRows(viewer, options).find((r) => r.key === f.dataset.legend);
    if (f?.dataset.value !== undefined && row)
      void viewer.execute('legend.hover', { address: row.layer, entry: f.dataset.value });
  };
  // the pointer: one pair of listeners on the part, so a redraw under the pointer cannot lose a leave. Over an entry it
  // hovers the entry's items, over anything else in the part (a title, a gap) or out of the part it clears the hover.
  host.addEventListener('pointerover', (ev) => {
    const el = ev.target instanceof Element ? ev.target.closest<HTMLElement>('[role="option"]') : null;
    const t = el && targets.get(el);
    void viewer.execute('legend.hover', t ? { address: t.address, entry: t.entry } : {});
  });
  host.addEventListener('pointerleave', () => void viewer.execute('legend.hover', {}));
  // in the capture phase: a key on a listbox is the part's whatever its listener order (the listboxes are made anew)
  host.addEventListener('keydown', onKey, true);
  host.addEventListener('focusin', syncFocus);
  // leaving the listboxes (not moving between them, nor a draw replacing one): the focused name and the hover cleared
  host.addEventListener('focusout', (ev) => {
    if (redrawing || !lists.includes(ev.target as HTMLElement)) return;
    if (lists.includes(ev.relatedTarget as HTMLElement)) return;
    nameEl.textContent = '';
    void viewer.execute('legend.hover', {});
  });
  const unlisten = [
    viewer.legends.legends.listen(draw),
    viewer.legends.hover.listen(draw),
    viewer.legends.cvdSafe.listen(draw),
    viewer.legends.open.listen(draw),
    // what is drawn moved (a pan, a tile arriving): an entry's action with it
    viewer.legends.drawn.listen(draw),
    // a channel's place changing is no change of what the rows show; a theme's tokens change their colors
    viewer.highlight.version.listen(() => highlightKey() !== shownKey && draw()),
    viewer.tokensVersion.listen(() => highlightKey() !== shownKey && draw()),
  ];
  draw();
  if (eyes)
    void loadLegendEyes().then((m) => {
      if (retired) return;
      untips = m.eyeTooltips(root);
      draw();
    });
  return () => {
    retired = true;
    for (const u of unlisten) u();
    for (const end of eyeScopes) end();
    closeMenu?.();
    untips?.();
    root.remove();
  };
}

/** The default mount (`SeqViewerSpec.ui.legends`): every legend, after whatever is in the target. */
export const legendsMount = (viewer: SeqViewer, target: HTMLElement): (() => void) => mountLegend(target, viewer);
