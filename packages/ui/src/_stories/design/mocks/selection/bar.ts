/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The selection bar (draft M3): the selection in the app's words with its count, ✕, Narrow to per kind for a mixed
// set, two actions with reasons, ⋯ for the selection's menu. Hidden with nothing selected; one line, its words cut.

import { h } from './dom.js';
import { type ContextMenus, SelectionKind } from './menus.js';
import type { Store } from './store.js';

const plural = (n: number, one: string, many: string) => `${n} ${n === 1 ? one : many}`;

export function SelectionBar(store: Store, menus: ContextMenus, root: HTMLElement): HTMLElement {
  const bar = h('div', { class: 'mk-bar', role: 'toolbar', 'aria-label': 'Selection', hidden: true });

  const render = () => {
    const keys = [...store.selection];
    bar.hidden = keys.length === 0;
    if (!keys.length) return bar.replaceChildren();
    const files = keys.filter((k) => store.items.get(k).kind === 'file');
    const folders = keys.filter((k) => store.items.get(k).kind === 'folder');
    const parts = [
      files.length && plural(files.length, 'file', 'files'),
      folders.length && plural(folders.length, 'folder', 'folders'),
    ].filter(Boolean);
    // one kind: its noun after the count; a mixed set says what is in it
    const words =
      files.length && folders.length
        ? `selected: ${parts.join(', ')}`
        : files.length
          ? plural(files.length, 'file', 'files').replace(/^\d+ /, '')
          : plural(folders.length, 'folder', 'folders').replace(/^\d+ /, '');
    const action = (id: string, label: string, reason: string | undefined, run: () => void) =>
      h(
        'button',
        {
          type: 'button',
          'data-action': id,
          'aria-disabled': reason ? 'true' : undefined,
          title: reason,
          onclick: () => {
            if (!reason) run();
          },
        },
        label,
      );
    const archived = keys.some((k) => store.items.inArchive(k));
    bar.replaceChildren(
      h(
        'button',
        {
          type: 'button',
          class: 'mk-grow',
          'data-part': 'label',
          title: 'Focus the selection',
          style: 'justify-content: start;',
          onclick: () => store.say(`Focus: ${keys.length} ${words}`),
        },
        h('span', { class: 'mk-count' }, String(keys.length)),
        ` ${words}`,
      ),
      h(
        'button',
        {
          type: 'button',
          'aria-label': 'Clear the selection',
          'data-part': 'clear',
          onclick: () => store.port.clear(),
        },
        '✕',
      ),
      ...(files.length && folders.length
        ? [
            h(
              'button',
              { type: 'button', 'data-narrow': 'file', onclick: () => store.port.set(files) },
              `Narrow to files ${files.length}`,
            ),
            h(
              'button',
              { type: 'button', 'data-narrow': 'folder', onclick: () => store.port.set(folders) },
              `Narrow to folders ${folders.length}`,
            ),
          ]
        : []),
      action('compare', 'Compare', keys.length === 2 ? undefined : 'Pick exactly two items', () =>
        store.say('Compare: 2 items'),
      ),
      action('archive', 'Archive', archived ? 'Some are already archived' : undefined, () =>
        store.say(`Archive: ${keys.length} ${words}`),
      ),
      h(
        'button',
        {
          type: 'button',
          'aria-label': 'More for the selection',
          'aria-haspopup': 'menu',
          'data-part': 'more',
          onclick: (e: Event) => {
            const r = (e.currentTarget as HTMLElement).getBoundingClientRect();
            menus.open(root, { x: r.left, y: r.bottom + 2 }, { kind: SelectionKind, id: '*' });
          },
        },
        '⋯',
      ),
    );
  };
  store.subscribe(render);
  render();
  return bar;
}
