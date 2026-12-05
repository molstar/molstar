/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Find in the command menu (draft M4): find sources, a query box over the list, answers under captions with their
// counts, Show all past eight, a row picks or opens its menu. The mock's own panel in the command menu's look.

import { Css, h } from './dom.js';
import { type ContextMenus, installMenuRoutes, type Target } from './menus.js';
import type { Store } from './store.js';

export const FindMostRows = 8;
/** The query is searched this long after the last key (a frame). */
export const FindDebounceMs = 16;

export interface FindAnswer {
  readonly label: string;
  readonly detail?: string;
  /** What a row's menu is about. */
  readonly target: Target;
  /** What a pick selects. */
  readonly select?: string;
}
export interface FindGroup {
  readonly id: string;
  readonly title: string;
  readonly answers: readonly FindAnswer[];
}
export interface FindSource {
  readonly id: string;
  readonly title: string;
  /** Opens a find mode of this source alone. */
  readonly prefix?: string;
  search(query: string, signal: AbortSignal): Promise<FindGroup> | FindGroup;
}

/** The mock's two sources: "Files" (sync) and "Symbols" (answers a moment later, cancelled by the next query). */
export function sampleSources(store: Store, symbolsMs = 120): FindSource[] {
  const { items } = store;
  const symbols = items.ofKind('file').flatMap((f) => {
    const stem = f.name.replace(/\.[^.]+$/, '').replace(/[^a-z0-9]/gi, '_');
    return [`parse_${stem}`, `Render_${stem}`].map((name) => ({ name, file: f.id }));
  });
  const has = (text: string, q: string) => text.toLowerCase().includes(q.toLowerCase());
  return [
    {
      id: 'files',
      title: 'Files',
      prefix: '/',
      search: (q) => ({
        id: 'files',
        title: 'Files',
        answers: items.all
          .filter((i) => i.kind !== 'shape' && has(i.name, q))
          .map((i) => ({
            label: i.name,
            detail: i.kind === 'folder' ? 'folder' : items.get(i.parent!).name,
            target: { kind: i.kind, id: i.id },
            select: i.id,
          })),
      }),
    },
    {
      id: 'symbols',
      title: 'Symbols',
      prefix: '@',
      search: (q, signal) =>
        new Promise<FindGroup>((resolve) => {
          const done = () =>
            resolve({
              id: 'symbols',
              title: 'Symbols',
              answers: symbols
                .filter((s) => has(s.name, q))
                .map((s) => ({
                  label: s.name,
                  detail: items.get(s.file).name,
                  target: { kind: 'symbol', id: `sym:${s.name}` },
                  select: s.file,
                })),
            });
          const t = setTimeout(done, symbolsMs);
          signal.addEventListener('abort', () => {
            clearTimeout(t);
            resolve({ id: 'symbols', title: 'Symbols', answers: [] });
          });
        }),
    },
  ];
}

export interface FindPanelOptions {
  readonly sources: readonly FindSource[];
  /** A row's pick (the app's: select it, fly to it). */
  pick?(answer: FindAnswer): void;
}

export interface FindPanel {
  readonly el: HTMLElement;
  readonly input: HTMLInputElement;
  readonly dispose: () => void;
}

const Hint = 'Type to find. “/” finds files only, “@” symbols only.';

export function createFindPanel(store: Store, menus: ContextMenus, o: FindPanelOptions): FindPanel {
  const el = h('div', { class: 'mk mk-find', style: 'width: 460px;' });
  const input = h('input', {
    type: 'text',
    role: 'combobox',
    'aria-label': 'Find',
    'aria-expanded': 'true',
    'aria-controls': 'mk-find-list',
    placeholder: 'Find files and symbols',
    autocomplete: 'off',
  }) as HTMLInputElement;
  const hint = h('div', { class: 'mk-find-hint', 'aria-live': 'polite' }, Hint);
  const list = h('div', { class: 'mk-find-list', id: 'mk-find-list', role: 'listbox' });
  el.append(h('style', {}, Css), input, hint, list);

  let timer: ReturnType<typeof setTimeout> | undefined;
  let ctl: AbortController | undefined;
  let groups: FindGroup[] = [];
  const shownAll = new Set<string>();
  let focus = 0;

  /** The sources a query asks, and its text without the prefix. */
  const parse = (q: string): { sources: readonly FindSource[]; text: string } => {
    const by = o.sources.find((s) => s.prefix && q.startsWith(s.prefix));
    return by ? { sources: [by], text: q.slice(by.prefix!.length).trim() } : { sources: o.sources, text: q.trim() };
  };

  const rows = () => [...list.querySelectorAll<HTMLElement>('[data-row]')];
  const paint = () => {
    const all = rows();
    focus = Math.max(0, Math.min(focus, all.length - 1));
    all.forEach((r, i) => {
      r.toggleAttribute('data-focus', i === focus);
      r.setAttribute('aria-selected', String(i === focus));
    });
    if (all[focus]) input.setAttribute('aria-activedescendant', all[focus].id);
    else input.removeAttribute('aria-activedescendant');
    all[focus]?.scrollIntoView?.({ block: 'nearest' });
  };

  const answerOf = new WeakMap<Element, FindAnswer>();
  const draw = () => {
    list.replaceChildren();
    let n = 0;
    for (const g of groups) {
      if (!g.answers.length) continue;
      const all = shownAll.has(g.id);
      const shown = all ? g.answers : g.answers.slice(0, FindMostRows);
      list.append(
        h(
          'div',
          { class: 'mk-cap', role: 'presentation', 'data-caption': g.id },
          h('span', {}, g.title),
          h('span', {}, String(g.answers.length)),
        ),
      );
      for (const a of shown) {
        const row = h(
          'div',
          {
            class: 'mk-row',
            role: 'option',
            id: `mk-find-${n++}`,
            'data-row': '',
            'data-key': a.target.id,
            'data-kind': a.target.kind,
          },
          h('span', { class: 'mk-label' }, a.label),
          h('span', { class: 'mk-muted' }, a.detail ?? ''),
          h(
            'button',
            {
              type: 'button',
              class: 'mk-btn mk-more',
              'aria-label': `Menu for ${a.label}`,
              'aria-haspopup': 'menu',
              tabindex: -1,
              onclick: (e: Event) => {
                e.stopPropagation();
                const r = (e.currentTarget as HTMLElement).getBoundingClientRect();
                menus.open(el, { x: r.left, y: r.bottom + 2 }, a.target);
              },
            },
            '⋯',
          ),
        );
        answerOf.set(row, a);
        list.append(row);
      }
      if (!all && g.answers.length > FindMostRows) {
        list.append(
          h(
            'div',
            {
              class: 'mk-row',
              role: 'option',
              id: `mk-find-${n++}`,
              'data-row': '',
              'data-show-all': g.id,
              style: 'color: var(--msui-text-muted);',
            },
            `Show all ${g.answers.length}`,
          ),
        );
      }
    }
    paint();
  };

  const run = async () => {
    ctl?.abort();
    const { sources, text } = parse(input.value);
    if (!text) {
      groups = [];
      hint.textContent = input.value ? 'Type after the prefix.' : Hint;
      return draw();
    }
    const mine = (ctl = new AbortController());
    hint.textContent = 'Searching…';
    const found = await Promise.all(sources.map((s) => s.search(text, mine.signal)));
    // a newer query took over
    if (mine.signal.aborted) return;
    groups = found;
    shownAll.clear();
    focus = 0;
    const total = found.reduce((n, g) => n + g.answers.length, 0);
    hint.textContent = total ? `${total} found` : 'Nothing found.';
    draw();
  };
  input.addEventListener('input', () => {
    clearTimeout(timer);
    timer = setTimeout(run, FindDebounceMs);
  });

  const pickRow = (row: HTMLElement | undefined) => {
    if (!row) return;
    const g = row.dataset.showAll;
    if (g) {
      shownAll.add(g);
      const at = rows().indexOf(row);
      draw();
      focus = at;
      return paint();
    }
    const a = answerOf.get(row);
    if (!a) return;
    if (a.select) store.port.set([a.select]);
    store.say(`Picked ${a.label}`);
    o.pick?.(a);
  };
  list.addEventListener('click', (e) => pickRow((e.target as Element).closest<HTMLElement>('[data-row]') ?? undefined));
  list.addEventListener('pointermove', (e) => {
    const i = rows().indexOf((e.target as Element).closest<HTMLElement>('[data-row]') as HTMLElement);
    if (i >= 0 && i !== focus) {
      focus = i;
      paint();
    }
  });
  input.addEventListener('keydown', (e) => {
    const move = (i: number) => {
      e.preventDefault();
      focus = i;
      paint();
    };
    if (e.key === 'ArrowDown') return move(focus + 1);
    if (e.key === 'ArrowUp') return move(focus - 1);
    if (e.key === 'Enter') {
      e.preventDefault();
      return pickRow(rows()[focus]);
    }
    if (e.key === 'Escape' && input.value) {
      e.preventDefault();
      e.stopPropagation();
      input.value = '';
      return void run();
    }
    if (e.key === 'ContextMenu' || (e.shiftKey && e.key === 'F10')) {
      const row = rows()[focus];
      const a = row && answerOf.get(row);
      if (!a) return;
      e.preventDefault();
      const r = row.getBoundingClientRect();
      menus.open(el, { x: r.left + 12, y: r.bottom }, a.target);
    }
  });

  const off = installMenuRoutes(
    list,
    (at, target) => menus.open(el, at, target),
    (from) => {
      const row = (from as Element | null)?.closest?.<HTMLElement>('[data-row][data-key]');
      return row ? { target: { kind: row.dataset.kind!, id: row.dataset.key! }, anchor: row } : undefined;
    },
  );
  return {
    el,
    input,
    dispose: () => {
      clearTimeout(timer);
      ctl?.abort();
      off();
    },
  };
}
