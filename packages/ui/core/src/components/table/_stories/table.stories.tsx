/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The bounded table (table §1): the first 1,000 of 50,000 rows, sortable columns, widths kept, the selection grammar
// and a row's menu; and an empty one. Light and dark.

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Note, page, story, ThemePair } from '../../../_stories/support.js';
import { state } from '../../../state.js';
import { Show } from '../../../dom/index.js';
import { FloatingCard } from '../../card/floating-card.js';
import { openMenu } from '../../context-menu/context-menu.js';
import { Floating } from '../../popover/floating.js';
import { Table, type TableColumn, type TableSort } from '../table.js';

const meta: Meta = { title: 'Components/Table' };
export default meta;

interface Entry {
  readonly id: number;
  readonly name: string;
  readonly kind: string;
  readonly size: number;
}

const Kinds = ['Text', 'Image', 'Archive', 'Folder', 'Audio'];
const Words = ['north', 'amber', 'quiet', 'river', 'stone', 'cedar', 'lumen', 'orbit'];

/** `n` fake entries, deterministic. */
function entries(n: number): Entry[] {
  return Array.from({ length: n }, (_, i) => ({
    id: i + 1,
    name: `${Words[i % Words.length]}-${Words[(i * 5 + 3) % Words.length]}-${i + 1}`,
    kind: Kinds[(i * 3) % Kinds.length],
    size: ((i * 7919) % 99_991) * 13,
  }));
}

const All = entries(50_000);
const Shown = All.slice(0, 1000);

const Columns: readonly TableColumn<Entry>[] = [
  {
    id: 'name',
    label: 'Name',
    width: 200,
    minWidth: 80,
    cell: (e) => e.name,
    sort: (a, b) => a.name.localeCompare(b.name),
  },
  { id: 'kind', label: 'Kind', width: 100, cell: (e) => e.kind, sort: (a, b) => a.kind.localeCompare(b.kind) },
  {
    id: 'size',
    label: 'Size',
    width: 110,
    align: 'end',
    cell: (e) => e.size.toLocaleString('en-US'),
    sort: (a, b) => a.size - b.size,
  },
];

function Bounded() {
  const selected = state<ReadonlySet<number>>(new Set());
  const sort = state<TableSort | undefined>(undefined);
  const widths = state<Readonly<Record<string, number>>>({});
  return (
    <div class="msui-surface" style="width: 460px; height: 360px; display: flex; flex-direction: column;">
      <Table
        rows={state(Shown)}
        rowKey={(e) => e.id}
        columns={Columns}
        sort={sort}
        widths={widths}
        total={state(All.length)}
        selection={{
          value: selected,
          set: (keys) => selected.set(new Set(keys)),
          clear: () => selected.set(new Set()),
        }}
        menu={(e, anchor) =>
          openMenu({ below: anchor }, [
            { id: 'open', label: `Open ${e.name}`, run: () => {} },
            { id: 'copy', label: 'Copy name', run: () => {} },
          ])
        }
        aria-label="Files"
      />
    </div>
  );
}

/**
 * The first 1,000 of 50,000 entries: press a header to sort (ascending, descending, none), drag a header's edge or use
 * its menu (right-click, the menu key) for Wider, Narrower and Fit; click, Shift, Cmd or Ctrl to select; the arrows,
 * Home, End and the page keys move; the menu key or a right-click opens a row's menu.
 */
export const Bounded_: StoryObj = {
  name: 'Bounded',
  render: () =>
    story(() => (
      <div style={page}>
        <Note>The first 1,000 of 50,000 rows: the header says so, the exact in its tip.</Note>
        <ThemePair children={() => <Bounded />} />
      </div>
    )),
};

/** No rows: the header kept, the caller's line under it, the grid's one row (↓ from the header reaches it). */
export const Empty: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <Note>Tab to the header, then ↓: the line is the grid's one row, read as its one cell; ↑ goes back.</Note>
        <ThemePair
          children={() => (
            <div class="msui-surface" style="width: 460px; height: 160px; display: flex; flex-direction: column;">
              <Table
                rows={state<readonly Entry[]>([])}
                rowKey={(e) => e.id}
                columns={Columns}
                empty="No files match"
                aria-label="Files"
              />
            </div>
          )}
        />
      </div>
    )),
};

function WithCard() {
  const over = state<{ readonly entry: Entry; readonly el: HTMLElement } | undefined>(undefined);
  return (
    <div class="msui-surface" style="width: 460px; height: 260px; display: flex; flex-direction: column;">
      <Table
        rows={state(Shown)}
        rowKey={(e) => e.id}
        columns={Columns}
        onOver={(entry, el) => over.set(entry && el && { entry, el })}
        aria-label="Files"
      />
      <Show when={over}>
        {({ entry, el }) => (
          <Floating anchor={el} placement="right" gap={8} onGone={() => over.set(undefined)}>
            <FloatingCard title={entry.name} folds={false} width={180}>
              {entry.kind}, {entry.size.toLocaleString('en-US')} bytes
            </FloatingCard>
          </Floating>
        )}
      </Show>
    </div>
  );
}

/** A card beside the row the pointer or the focus is on (`onOver`): a `FloatingCard` without a Fold, in a `Floating`. */
export const CardBesideARow: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <Note>Point at a row, or Tab in and use the arrows.</Note>
        <WithCard />
      </div>
    )),
};
