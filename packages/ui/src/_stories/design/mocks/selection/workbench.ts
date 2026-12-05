/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The workbench the grammar, bar and menu mocks share: a tree of files and a flat list over one selection, a canvas
// of shapes with a legend, the bar over them, a log line. Neutral stand-ins; the menus by kind on every surface.

import { Css, h } from './dom.js';
import { ListSelection } from './grammar.js';
import { SelectionBar } from './bar.js';
import { makeMenus } from './kinds.js';
import { type ContextMenus, installMenuRoutes, type Target } from './menus.js';
import { menuIsOpen, type RowSpec, RowsView } from './rows-view.js';
import { Store } from './store.js';

export interface WorkbenchOptions {
  readonly bar?: boolean;
  readonly menus?: boolean;
  /** A held press on a mouse opens the menu too (touch always does). */
  readonly hold?: boolean;
}

export interface Workbench {
  readonly el: HTMLElement;
  readonly store: Store;
  readonly menus: ContextMenus;
  readonly tree: RowsView;
  readonly list: RowsView;
  readonly canvas: HTMLElement;
  readonly legend: HTMLElement;
  readonly filter: HTMLInputElement;
  readonly dispose: () => void;
}

export function createWorkbench(options: WorkbenchOptions = {}, store = new Store()): Workbench {
  const { items } = store;
  const el = h('div', { class: 'mk' });
  const disposers: (() => void)[] = [];

  // --- the tree: folders open and close; the rows as shown
  const open = new Set(['f:docs']);
  const treeRows = (): RowSpec[] =>
    items
      .ofKind('folder')
      .flatMap((f) => [
        { key: f.id, kind: 'folder', label: f.name, level: 0, color: f.color, expandable: true, open: open.has(f.id) },
        ...(open.has(f.id)
          ? items.children(f.id).map((c) => ({ key: c.id, kind: 'file', label: c.name, level: 1, color: f.color }))
          : []),
      ]);
  const tree: RowsView = new RowsView({
    role: 'tree',
    label: 'Tree',
    store,
    selection: new ListSelection(store.port, () => tree.rowKeys),
    onToggle: (key, on) => {
      if (on) open.add(key);
      else open.delete(key);
      tree.setRows(treeRows());
    },
  });
  tree.setRows(treeRows());

  // --- the flat list over the filter's hits
  const filter = h('input', {
    type: 'search',
    placeholder: 'Filter',
    'aria-label': 'Filter the list',
  }) as HTMLInputElement;
  const list: RowsView = new RowsView({
    role: 'listbox',
    label: 'List',
    store,
    selection: new ListSelection(store.port, () => list.rowKeys),
  });
  const listRows = (): RowSpec[] =>
    items
      .ofKind('file')
      .filter((f) => f.name.toLowerCase().includes(filter.value.trim().toLowerCase()))
      .map((f) => ({ key: f.id, kind: 'file', label: f.name, level: 0, color: items.folderOf(f.id).color }));
  list.setRows(listRows());
  filter.addEventListener('input', () => list.setRows(listRows()));

  // --- the canvas and its legend: Shift adds and Mod toggles there (a canvas has no order)
  const canvasSel = new ListSelection(store.port, () => []);
  const shapes = items.ofKind('shape');
  const clip: Record<string, string> = {
    circle: 'border-radius: 50%;',
    square: 'border-radius: 3px;',
    triangle: 'clip-path: polygon(50% 0, 100% 100%, 0 100%);',
  };
  const canvas = h(
    'div',
    { class: 'mk-canvas', role: 'group', 'aria-label': 'Canvas' },
    ...shapes.map((s) =>
      h('div', {
        class: 'mk-shape',
        'data-key': s.id,
        'data-kind': 'shape',
        title: `${items.get(s.parent!).name} · ${s.name}`,
        style: `left: ${s.x}%; top: ${s.y}%; background: ${items.folderOf(s.id).color}; ${clip[s.form!]}`,
      }),
    ),
  );
  canvas.addEventListener('click', (e) => {
    const key = (e.target as Element).closest<HTMLElement>('[data-key]')?.dataset.key;
    if (!key) return void store.port.clear();
    const file = items.get(key).parent!;
    if (e.shiftKey) store.port.set([...new Set([...store.selection, file])]);
    else canvasSel.fromPointer({ ...e, shiftKey: false, metaKey: e.metaKey, ctrlKey: e.ctrlKey }, file);
  });
  canvas.addEventListener('pointerover', (e) => {
    const key = (e.target as Element).closest<HTMLElement>('[data-key]')?.dataset.key;
    if (key && !menuIsOpen()) store.hover(key);
  });
  canvas.addEventListener('pointerleave', () => {
    if (!menuIsOpen()) store.hover(undefined);
  });

  const legendSel = new ListSelection(store.port, () => items.ofKind('folder').map((f) => f.id));
  const legend = h(
    'div',
    { class: 'mk-legend', role: 'group', 'aria-label': 'Legend' },
    ...items.ofKind('folder').map((f) =>
      h(
        'button',
        {
          type: 'button',
          'data-key': f.id,
          'data-kind': 'folder',
          'aria-pressed': 'false',
          onclick: (e: MouseEvent) => legendSel.fromPointer(e, f.id),
          onpointerenter: () => !menuIsOpen() && store.hover(f.id),
          onpointerleave: () => !menuIsOpen() && store.hover(undefined),
        },
        h('span', { class: 'mk-dot', style: `background: ${f.color}` }),
        f.name,
      ),
    ),
  );

  const log = h('p', { class: 'mk-log', 'aria-live': 'polite' });
  const refresh = () => {
    for (const s of canvas.children as unknown as Iterable<HTMLElement>) {
      const item = items.get(s.dataset.key!);
      s.toggleAttribute('data-selected', store.isMember(item));
      s.toggleAttribute('data-hover', store.isHovered(item));
    }
    for (const b of legend.children as unknown as Iterable<HTMLElement>) {
      b.setAttribute('aria-pressed', String(store.selection.has(b.dataset.key!)));
      b.toggleAttribute('data-hover', store.hovered === b.dataset.key);
    }
    log.textContent = store.message ? `ran: ${store.message}` : '';
  };
  disposers.push(store.subscribe(refresh));
  refresh();

  const menus = makeMenus(store);
  if (options.menus) {
    disposers.push(
      installMenuRoutes(
        el,
        (at, target: Target) => menus.open(el, at, target),
        (from) => {
          const at = from as Element | null;
          // the keys' target is a list, its focused row the thing
          const row =
            at?.closest?.<HTMLElement>('[data-key]') ??
            at?.closest?.('.mk-rows')?.querySelector<HTMLElement>('[data-cursor]');
          return row ? { target: { kind: row.dataset.kind!, id: row.dataset.key! }, anchor: row } : undefined;
        },
        { hold: options.hold },
      ),
    );
  }

  el.append(
    h('style', {}, Css),
    ...(options.bar ? [SelectionBar(store, menus, el)] : []),
    h(
      'div',
      { class: 'mk-cols' },
      h('section', { class: 'mk-card' }, h('header', {}, 'Files'), tree.el),
      h('section', { class: 'mk-card' }, h('header', {}, 'List', filter), list.el),
    ),
    h('section', { class: 'mk-card' }, h('header', {}, 'Canvas'), canvas, legend),
    log,
  );
  return { el, store, menus, tree, list, canvas, legend, filter, dispose: () => disposers.forEach((d) => d()) };
}
