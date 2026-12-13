/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The grammar's table (selection §1) run against every list that takes it, by real events on its DOM: `Tree`,
// `VirtualList`, `OptionList` (many and one), `GroupedList`, and a tree of one pick (`selectionOfOne`). A list opting out
// of a row names it and why.

import type { State } from '@molstar/core/reactive';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { GroupedList } from '../../components/list/grouped-list.js';
import { OptionList, type SelectOption } from '../../components/select/select.js';
import { selectionOfOne, Tree } from '../../components/tree/tree.js';
import { VirtualList } from '../../components/virtual-list/virtual-list.js';
import { DomHost, flush, render } from '../../dom/index.js';
import { ViewRow } from '../../shell/view-frame.js';
import { state } from '../../state.js';
import { ListSelection, type SelectionPort } from '../list-selection.js';
import { type GrammarList, grammarCases, heard, type MountedList, type MountOptions } from './grammar-table.js';

const Keys = Array.from({ length: 12 }, (_, i) => `k${i}`);

// Frames run by hand: a tree's key lands its move in the frame (tree §1).
const host = DomHost.requestAnimationFrame;
let frames: ((t: number) => void)[] = [];
beforeEach(() => {
  frames = [];
  DomHost.requestAnimationFrame = (f) => {
    frames.push(f);
    return frames.length;
  };
});
afterEach(() => {
  DomHost.requestAnimationFrame = host;
  document.body.innerHTML = '';
});

async function settle() {
  for (let i = 0; i < 10; i++) {
    await Promise.resolve();
    flush();
    if (!frames.length) break;
    for (const f of frames.splice(0)) f(0);
  }
  await Promise.resolve();
  flush();
}

function portOf(members: readonly string[]): { selected: State<ReadonlySet<string>>; port: SelectionPort<string> } {
  const selected = state<ReadonlySet<string>>(new Set(members));
  return {
    selected,
    port: { value: selected, set: (keys) => selected.set(new Set(keys)), clear: () => selected.set(new Set()) },
  };
}

/** A list's parent, hearing the keys that go past it. */
function container() {
  const el = document.createElement('div');
  const outside: string[] = [];
  el.addEventListener('keydown', (e) => outside.push(e.key));
  document.body.append(el);
  return { el, outside };
}

/** What every list shares: its members in the rows' order, the drawn rows, the focused row by a key attribute. */
function mounted(
  c: { el: HTMLElement; outside: string[] },
  o: {
    row: (key: string) => HTMLElement;
    field: () => HTMLElement;
    members: () => ReadonlySet<string>;
    replace: (keys: readonly string[]) => void;
    keyOf: (el: Element) => string | undefined;
    dispose: () => void;
    first?: (el: Element | null) => boolean;
  },
): MountedList {
  return {
    keys: Keys,
    row: o.row,
    get field() {
      return o.field();
    },
    members: () => Keys.filter((k) => o.members().has(k)),
    replace: async (keys) => {
      o.replace(keys);
      await settle();
    },
    drawn: () => Keys.filter((k) => o.row(k)?.getAttribute('aria-selected') === 'true'),
    focused: () => {
      const at = document.activeElement;
      return at && c.el.contains(at) ? o.keyOf(at) : undefined;
    },
    first: o.first,
    outside: c.outside,
    settle,
    dispose: o.dispose,
  };
}

const field = () => (<input type="text" aria-label="Note" />) as HTMLInputElement;

function mountTree(one: boolean, o: MountOptions = {}): MountedList {
  const rows = state<readonly { id: string }[]>(Keys.map((id) => ({ id })));
  const { selected, port } = portOf([]);
  const picked = state<string | undefined>(undefined);
  const selection = one
    ? selectionOfOne(picked, {
        rows: () => rows.value.map((r) => r.id),
        pick: (key) => picked.set(key),
        unpick: () => picked.set(undefined),
      })
    : new ListSelection<string>({ port, rows: () => rows.value.map((r) => r.id), said: o.said });
  const c = container();
  const dispose = render(
    () => (
      <Tree
        rows={rows}
        rowKey={(r) => r.id}
        level={() => 0}
        selection={selection}
        render={(r) => ({ label: r.id, trailing: r.id === Keys[1] ? field() : undefined })}
        aria-label="Rows"
      />
    ),
    c.el,
  );
  flush();
  const item = (id: string) => c.el.querySelector<HTMLElement>(`[data-tree-key="${id}"] [role="treeitem"]`)!;
  return mounted(c, {
    row: item,
    field: () => c.el.querySelector<HTMLElement>('input')!,
    members: () => (one ? new Set(picked.value === undefined ? [] : [picked.value]) : selected.value),
    replace: (keys) => (one ? picked.set(keys[0]) : selected.set(new Set(keys))),
    keyOf: (el) => el.closest<HTMLElement>('[data-tree-key]')?.dataset.treeKey,
    dispose,
  });
}

function mountVirtualList(_members?: readonly string[], o: MountOptions = {}): MountedList {
  const items = state<readonly string[]>(Keys);
  const { selected, port } = portOf([]);
  const off = o.disabledAt === undefined ? undefined : Keys[o.disabledAt];
  const selection = new ListSelection<string>({
    port,
    rows: () => items.value,
    disabled: (k) => k === off,
    said: o.said,
  });
  const c = container();
  const dispose = render(
    () => (
      <VirtualList items={items.asReadonly} itemKey={(k) => k} selection={selection} role="listbox" aria-label="Rows">
        {(k) => (
          <ViewRow
            role="option"
            tabIndex={-1}
            label={k}
            data-k={k}
            aria-disabled={k === off ? 'true' : undefined}
            trailing={k === Keys[1] ? field() : null}
          />
        )}
      </VirtualList>
    ),
    c.el,
  );
  flush();
  return mounted(c, {
    row: (k) => c.el.querySelector<HTMLElement>(`[data-k="${k}"]`)!,
    field: () => c.el.querySelector<HTMLElement>('input')!,
    members: () => selected.value,
    replace: (keys) => selected.set(new Set(keys)),
    keyOf: (el) => el.closest<HTMLElement>('[data-k]')?.dataset.k,
    dispose,
  });
}

function mountOptionList(many: boolean, o: MountOptions = {}): MountedList {
  // twelve options: a long list, its search field on top (`SearchFrom`)
  const options: SelectOption[] = Keys.map((k) => [k, `Option ${k}`]);
  const { selected, port } = portOf([]);
  const value = state<string | undefined>(undefined);
  const c = container();
  const dispose = render(
    () => (
      <OptionList
        options={options}
        {...(o.disabledAt === undefined ? {} : { disabled: { [Keys[o.disabledAt]]: 'Not now' } })}
        {...(many ? { selection: port, said: o.said } : { value, onPick: (v: string) => value.set(v) })}
        onClose={vi.fn()}
        aria-label="Options"
      />
    ),
    c.el,
  );
  flush();
  // an option by its label (a disabled one's reason follows it)
  const option = (k: string) =>
    [...c.el.querySelectorAll<HTMLElement>('[role="option"]')].find((o) =>
      new RegExp(`^Option ${k}(?!\\d)`).test(o.textContent ?? ''),
    )!;
  return mounted(c, {
    row: option,
    field: () => c.el.querySelector<HTMLElement>('input')!,
    members: () => (many ? selected.value : new Set(value.value === undefined ? [] : [value.value])),
    replace: (keys) => (many ? selected.set(new Set(keys)) : value.set(keys[0])),
    keyOf: (el) => el.closest('[role="option"]')?.textContent?.match(/^Option (k\d+)/)?.[1],
    dispose,
  });
}

function mountGroupedList(_members?: readonly string[], o: MountOptions = {}): MountedList {
  const groups = state([{ key: 'g', label: 'Rows', rows: Keys.map((id) => ({ id })) }]);
  const { selected, port } = portOf([]);
  const c = container();
  const dispose = render(
    () => (
      <GroupedList
        groups={groups}
        rowKey={(r) => r.id}
        selection={port}
        said={o.said}
        render={(r) => ({ label: r.id, trailing: r.id === Keys[1] ? field() : undefined })}
        aria-label="Rows"
      />
    ),
    c.el,
  );
  flush();
  return mounted(c, {
    row: (k) => c.el.querySelector<HTMLElement>(`[data-entry="r:${k}"] [role="treeitem"]`)!,
    field: () => c.el.querySelector<HTMLElement>('input')!,
    members: () => selected.value,
    replace: (keys) => selected.set(new Set(keys)),
    keyOf: (el) => el.closest<HTMLElement>('[data-entry^="r:"]')?.dataset.entry?.slice(2),
    // Home lands on the group's head, before the first row
    first: (el) => !!el?.closest('[data-entry="g:g"]'),
    dispose,
  });
}

/** A list of one pick has no range, no toggle and no list keys (tree §1, `selectionOfOne`; a select's one value). */
const OnePick = {
  'Mod+click toggles, keeping the other members': 'one pick: a set of many changes nothing',
  'Shift+click ranges from the anchor, the anchor kept; with no anchor, a click': 'one pick: no range',
  'Shift with Mod replaces the selection with the range': 'one pick: no range',
  'a press moves the focus to the row pressed, with Mod or Shift too; Shift+↓ then grows the range':
    'one pick: no toggle, no range (a press picks)',
  'Shift+↑↓ move the focus and range from the anchor to the row moved to': 'one pick: Shift+↑↓ is a move',
  'Shift+↑↓ with no anchor range from the row the focus was on; a held key goes on': 'one pick: Shift+↑↓ is a move',
  'Shift+Home and Shift+End range from the anchor to the first and last row; with no anchor, from the focus':
    'one pick: Shift+Home and Shift+End are moves',
  'Shift+Home and Shift+End with the focus already at that end range from the anchor, the focus kept':
    'one pick: no range',
  'a disabled row is never taken: Shift+End, Shift+↓, Shift+click over it, Mod+A, a Shift press with no anchor':
    'one pick: no range',
  'Mod+A selects every shown row': 'one pick: it takes no list key',
  'a change of the selection from outside forgets the anchor': 'one pick: no range, no anchor to forget',
  'a range to an end and Mod+A say how many rows are selected, once; Shift+↑↓ and a press say nothing':
    'one pick: no range, nothing to count',
} as const;

/** The disabled-row row, and why a list without disabled rows opts out of it. */
const Disabled =
  'a disabled row is never taken: Shift+End, Shift+↓, Shift+click over it, Mod+A, a Shift press with no anchor';
const NoDisabled = 'no disabled row: a row it cannot take is muted, still a row (tree §4)';

/** A list in a layer: Escape is the layer's dismissal (it closes, the selection kept: keys K2, shell §4). */
const InLayer = 'a layer: Escape closes it and keeps the selection, its dismissal first';

const Lists: GrammarList[] = [
  { name: 'Tree', mount: (_, o) => mountTree(false, o), optOut: { [Disabled]: NoDisabled } },
  { name: 'VirtualList', mount: mountVirtualList },
  {
    name: 'OptionList (many)',
    mount: (_, o) => mountOptionList(true, o),
    optOut: { 'Escape clears and forgets the anchor; with nothing selected it goes on': InLayer },
  },
  {
    name: 'OptionList (one)',
    mount: () => mountOptionList(false),
    optOut: {
      ...OnePick,
      'Escape clears and forgets the anchor; with nothing selected it goes on': InLayer,
      "a Mac's ⌃-press is the context menu's, whatever else is held":
        'one pick: a click picks (macOS sends a ⌃-press no click)',
      'a button other than the primary is not taken': 'one pick: a click picks (another button sends no click)',
    },
  },
  { name: 'GroupedList', mount: mountGroupedList, optOut: { [Disabled]: NoDisabled } },
  {
    name: 'Tree (one pick)',
    mount: () => mountTree(true),
    optOut: {
      ...OnePick,
      'Escape clears and forgets the anchor; with nothing selected it goes on':
        "one pick: it takes no list key (the host's Escape)",
    },
  },
];

describe.each(Lists)('the grammar in $name', (list) => {
  for (const c of grammarCases(list)) {
    if (c.optOut) it.skip(`${c.name}: opted out (${c.optOut})`, () => {});
    else (c.fails ? it.fails : it)(c.name, () => c.run());
  }
});

describe.each([
  ['Tree', (o: MountOptions) => mountTree(false, o)],
  ['VirtualList', (o: MountOptions) => mountVirtualList(undefined, o)],
  ['OptionList (many)', (o: MountOptions) => mountOptionList(true, o)],
  ['GroupedList', (o: MountOptions) => mountGroupedList(undefined, o)],
] as const)('a range said in the list’s own words: %s', (_, mount) => {
  it('its `said` words the count of a range to an end', async () => {
    const t = mount({ said: (n) => `${n} rows picked` });
    await settle();
    heard();
    t.row(t.keys[2]).dispatchEvent(new MouseEvent('click', { bubbles: true, cancelable: true }));
    t.row(t.keys[2]).focus();
    await settle();
    document.activeElement!.dispatchEvent(
      new KeyboardEvent('keydown', { key: 'End', shiftKey: true, bubbles: true, cancelable: true }),
    );
    await settle();
    expect(heard()).toEqual([`${t.keys.length - 2} rows picked`]);
    t.dispose();
  });
});

describe.each([
  ['Tree (one pick)', () => mountTree(true)],
  ['OptionList (one)', () => mountOptionList(false)],
] as const)('a list of one pick: %s', (_, mount) => {
  it('Shift+↑↓ moves the focus, the pick unchanged (its opt-out of the range rows)', async () => {
    const t = mount();
    await settle();
    t.row(t.keys[2]).dispatchEvent(new MouseEvent('click', { bubbles: true, cancelable: true }));
    t.row(t.keys[2]).focus();
    await settle();
    document.activeElement!.dispatchEvent(
      new KeyboardEvent('keydown', { key: 'ArrowDown', shiftKey: true, bubbles: true, cancelable: true }),
    );
    await settle();
    expect(t.focused()).toBe(t.keys[3]);
    expect(t.members()).toEqual([t.keys[2]]);
    t.dispose();
  });
});
