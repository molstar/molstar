/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The selection grammar's table (selection §1) run against the table (table §1): its presses on cells and its keys on
// the focused cell, as every list's.

import { afterEach, describe, it } from 'vitest';
import { flush, flushFrame, render } from '../../../dom/index.js';
import { grammarCases, type MountedList } from '../../../selection/_test/grammar-table.js';
import { state } from '../../../state.js';
import { Table } from '../table.js';

afterEach(() => {
  document.body.innerHTML = '';
});

const Keys = Array.from({ length: 12 }, (_, i) => `k${i}`);

async function settle() {
  for (let i = 0; i < 3; i++) {
    await Promise.resolve();
    flushFrame();
    flush();
  }
}

function mountTable(): MountedList {
  const rows = state<readonly string[]>(Keys);
  const selected = state<ReadonlySet<string>>(new Set());
  const el = document.createElement('div');
  const outside: string[] = [];
  el.addEventListener('keydown', (e) => outside.push(e.key));
  document.body.append(el);
  const dispose = render(
    () => (
      <Table
        rows={rows}
        rowKey={(k) => k}
        columns={[
          { id: 'key', label: 'Key', cell: (k) => k },
          {
            id: 'note',
            label: 'Note',
            cell: (k) => (k === Keys[1] ? <input type="text" aria-label="Note" /> : `about ${k}`),
          },
        ]}
        selection={{ value: selected, set: (k) => selected.set(new Set(k)), clear: () => selected.set(new Set()) }}
        aria-label="Rows"
      />
    ),
    el,
  );
  flush();
  /** A row's first cell: what a press lands on and the focus goes to (the cursor's column stays the first). */
  const row = (k: string) =>
    [...el.querySelectorAll<HTMLElement>('[role="gridcell"]')].find(
      (c) => c.textContent === k && c.dataset.msuiCol === '0',
    )!;
  return {
    keys: Keys,
    row,
    get field() {
      return el.querySelector<HTMLElement>('input')!;
    },
    members: () => Keys.filter((k) => selected.value.has(k)),
    replace: async (keys) => {
      selected.set(new Set(keys));
      await settle();
    },
    drawn: () => Keys.filter((k) => row(k)?.parentElement?.getAttribute('aria-selected') === 'true'),
    focused: () => {
      const at = document.activeElement;
      if (!at || !el.contains(at)) return undefined;
      return at.closest('[role="row"]')?.firstElementChild?.textContent ?? undefined;
    },
    outside,
    settle,
    dispose,
  };
}

const NoDisabled = "no disabled row: a table's rows are all selectable (table §1)";

describe('the grammar in Table', () => {
  const list = {
    name: 'Table',
    mount: () => mountTable(),
    optOut: {
      'a disabled row is never taken: Shift+End, Shift+↓, Shift+click over it, Mod+A, a Shift press with no anchor':
        NoDisabled,
    },
  } as const;
  for (const c of grammarCases(list)) {
    if (c.optOut) it.skip(`${c.name}: opted out (${c.optOut})`, () => {});
    else it(c.name, () => c.run());
  }
});
