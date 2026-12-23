/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A table mounted in jsdom for the tests (table §1): fake rows, three columns, the parts by their roles.

import type { ReadonlyState, State } from '@molstar/core/reactive';
import { flush, render } from '../../../dom/index.js';
import type { SelectionPort } from '../../selection/list-selection.js';
import { state } from '../../../state.js';
import { Table, type TableColumn, type TableLabels, type TableSort } from '../table.js';

export interface Hit {
  readonly id: string;
  readonly name: string;
  readonly score: number;
}

/** `n` rows: ids `r0`…, names, scores that repeat (equal scores keep their order in a stable sort). */
export function hits(n: number): Hit[] {
  return Array.from({ length: n }, (_, i) => ({ id: `r${i}`, name: `Item ${i}`, score: (i * 7) % 10 }));
}

export const Columns: readonly TableColumn<Hit>[] = [
  {
    id: 'id',
    label: 'Id',
    width: 80,
    cell: (r) => r.id,
    sort: (a, b) => Number(a.id.slice(1)) - Number(b.id.slice(1)),
  },
  { id: 'name', label: 'Name', width: 160, minWidth: 60, cell: (r) => r.name },
  { id: 'score', label: 'Score', align: 'end', cell: (r) => String(r.score), sort: (a, b) => a.score - b.score },
];

export function mountTable(
  options: {
    rows?: State<readonly Hit[]>;
    columns?: readonly TableColumn<Hit>[];
    sort?: State<TableSort | undefined>;
    widths?: State<Readonly<Record<string, number>>>;
    total?: ReadonlyState<number>;
    selection?: SelectionPort<string>;
    menu?: (row: Hit, anchor: HTMLElement) => void;
    onOver?: (row: Hit | undefined, el: HTMLElement | undefined) => void;
    empty?: string;
    labels?: TableLabels;
    locale?: string;
  } = {},
) {
  const rows = options.rows ?? state<readonly Hit[]>(hits(100));
  const container = document.createElement('div');
  document.body.append(container);
  const dispose = render(
    () => (
      <Table
        rows={rows}
        rowKey={(r) => r.id}
        columns={options.columns ?? Columns}
        sort={options.sort}
        widths={options.widths}
        total={options.total}
        selection={options.selection}
        menu={options.menu}
        onOver={options.onOver}
        empty={options.empty}
        labels={options.labels}
        locale={options.locale}
        aria-label="Hits"
      />
    ),
    container,
  );
  flush();
  const grid = container.querySelector<HTMLElement>('[role="grid"]')!;
  const q = (sel: string) => [...grid.querySelectorAll<HTMLElement>(sel)];
  const t = {
    container,
    rows,
    grid,
    header: () => grid.querySelector<HTMLElement>('[role="row"][aria-rowindex="1"]')!,
    heads: () => q('[role="columnheader"]'),
    /** The rows made, in the window's order. */
    made: () => q('[role="row"]:not([aria-rowindex="1"])'),
    /** The row of `id` if made. */
    row: (id: string) => t.made().find((r) => r.firstElementChild?.textContent === id),
    cell: (id: string, col = 0) => t.row(id)?.children[col] as HTMLElement | undefined,
    /** The ids of the rows made, in order. */
    ids: () => t.made().map((r) => r.firstElementChild?.textContent ?? ''),
    /** The focused cell's row id and column ('header' for the header). */
    focused: () => {
      const at = document.activeElement as HTMLElement | null;
      const row = at?.parentElement;
      if (!at || !row || !grid.contains(at)) return undefined;
      const id = row.getAttribute('aria-rowindex') === '1' ? 'header' : (row.firstElementChild?.textContent ?? '');
      return { id, col: Number(at.dataset.msuiCol) };
    },
    key: (key: string, init: KeyboardEventInit = {}, on?: Element) => {
      const e = new KeyboardEvent('keydown', { key, bubbles: true, cancelable: true, ...init });
      (on ?? document.activeElement ?? document.body).dispatchEvent(e);
      flush();
      return e;
    },
    click: (el: Element, init: MouseEventInit = {}) => {
      el.dispatchEvent(new MouseEvent('click', { bubbles: true, cancelable: true, button: 0, ...init }));
      flush();
    },
    /** The column widths written on the grid (px). */
    width: (i: number) => grid.style.getPropertyValue(`--msui-table-w${i}`),
    dispose: () => {
      dispose();
      container.remove();
    },
  };
  return t;
}
