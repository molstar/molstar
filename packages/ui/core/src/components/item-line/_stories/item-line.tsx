/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import { ItemLine, type LineItem } from '../item-line.js';

// A line of items in a view's head (item-line §1): a flat line beside the title, no block and no name but the items'.

const Sorts = ['Name', 'Date', 'Size'];

export function HeadDemo(props: { width?: number }) {
  const width = new State(props.width ?? 420);
  const list = new State(true);
  const sort = new State('Name');
  const items: LineItem[] = [
    {
      id: 'sort',
      icon: 'list',
      label: 'Sort',
      caption: sort,
      menu: Sorts.map((s) => ({
        id: s,
        label: s,
        choice: true,
        on: derive(sort, (x) => x === s),
        run: () => sort.set(s),
      })),
      priority: 3,
    },
    // it says its width, and what it is in the menu
    {
      id: 'find',
      width: 130,
      view: () => <input placeholder="Find a file" aria-label="Find a file" style="width: 100%;" />,
      row: () => ({ id: 'find', label: 'Find a file', icon: 'search', run: () => {} }),
      priority: 1,
    },
    { id: 'list', icon: 'list', label: 'As a list', on: list, run: () => list.set(!list.value), priority: 2 },
    // it never leaves the line
    {
      id: 'add',
      icon: 'plus',
      label: 'Add a file',
      caption: 'Add',
      forms: ['full', 'icon'],
      priority: 4,
      run: () => {},
    },
  ];
  return (
    <div style="display: grid; gap: var(--msui-space-3); padding: var(--msui-space-3);">
      <label style="display: inline-flex; align-items: center; gap: var(--msui-space-2);">
        Width
        <input
          type="range"
          min="120"
          max="480"
          value={String(width.value)}
          aria-label="Width of the head"
          onInput={(e) => width.set(Number((e.currentTarget as HTMLInputElement).value))}
        />
      </label>
      <div
        data-head=""
        style={{
          display: 'flex',
          alignItems: 'center',
          gap: 'var(--msui-space-2)',
          width: derive(width, (w) => `${w}px`),
          height: 'var(--msui-header)',
          paddingInline: 'var(--msui-space-2)',
          boxShadow: 'inset 0 0 0 1px var(--msui-line)',
        }}
      >
        <strong>Files</strong>
        <ItemLine flat items={items} />
      </div>
    </div>
  );
}
