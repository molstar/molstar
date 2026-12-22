/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The selection bar's stories' bench (status §2): a stand-in list sharing one selection with the bar, its actions
// commands of a real `CommandManager`.

import { derive, State } from '@molstar/core/reactive';
import { commandItems } from '../../commands/items.js';
import { CommandManager } from '../../commands/manager.js';
import { openMenuAbove, openMenuBelow } from '../../components/context-menu/context-menu.js';
import { installTooltips } from '../../components/tooltip/tooltip.js';
import { For, onCleanup, setAttr, watch } from '../../dom/index.js';
import { ListSelection } from '../../components/selection/list-selection.js';
import { SelectionBar } from '../selection-bar.js';

interface Item {
  readonly id: string;
  readonly kind: 'file' | 'folder';
  readonly name: string;
}
const Items: readonly Item[] = [
  { id: 'docs', kind: 'folder', name: 'docs' },
  { id: 'readme', kind: 'file', name: 'README.md' },
  { id: 'notes', kind: 'file', name: 'notes.txt' },
  { id: 'source', kind: 'folder', name: 'source' },
  { id: 'main', kind: 'file', name: 'main.ts' },
  { id: 'util', kind: 'file', name: 'util.ts' },
];
const plural = (n: number, one: string, many: string) => `${n} ${n === 1 ? one : many}`;

/** The bench of the stories (and their test): a list, the bar (its ✕ giving the focus to the list), a log; `selected` the start. */
export function SelectionBench(props: { words?: boolean; narrow?: boolean; selected?: readonly string[] }) {
  const selection = new State<ReadonlySet<string>>(new Set(props.selected ?? ['readme', 'notes']));
  const log = new State('');
  const port = {
    value: selection.asReadonly,
    set: (keys: readonly string[]) => selection.set(new Set(keys)),
    clear: () => selection.set(new Set()),
  };
  const list = new ListSelection<string>({ port, rows: () => Items.map((i) => i.id) });
  const picked = () => Items.filter((i) => selection.value.has(i.id));
  const manager = new CommandManager<{ selected: readonly Item[] }>({
    context: derive(selection, () => ({ selected: picked() })),
    formats: { get: () => undefined },
  });
  manager.register([
    {
      id: 'compare',
      title: 'Compare',
      category: 'Selection',
      icon: 'copy',
      shortcut: { key: 'c', alt: true },
      when: (c) => (c.selected.length === 2 ? true : 'Pick exactly two items'),
      run: (_, c) => {
        log.set(`Compare: ${c.selected.map((i) => i.name).join(', ')}`);
        return {};
      },
    },
    {
      id: 'remove',
      title: 'Remove',
      category: 'Selection',
      icon: 'trash-2',
      shortcut: { key: 'Backspace' },
      when: (c) => (c.selected.some((i) => i.kind === 'folder') ? 'A folder is selected' : true),
      run: (_, c) => {
        log.set(`Remove: ${plural(c.selected.length, 'item', 'items')}`);
        return {};
      },
    },
  ]);
  const count = derive(selection, (s) => s.size);
  const kinds = derive(selection, () => {
    const files = picked().filter((i) => i.kind === 'file').length;
    const folders = picked().length - files;
    return [
      ...(files ? [{ id: 'file', label: 'files', count: files }] : []),
      ...(folders ? [{ id: 'folder', label: 'folders', count: folders }] : []),
    ];
  });
  // the app's words: one kind its noun, a mixed set what is in it
  const label = derive(kinds, (k) =>
    k.length > 1
      ? `${count.value} selected: ${k.map((x) => plural(x.count, x.label.slice(0, -1), x.label)).join(', ')}`
      : k.length
        ? plural(k[0].count, k[0].label.slice(0, -1), k[0].label)
        : '',
  );
  const actions = derive(manager.context, () => commandItems(manager, ['compare', 'remove']));
  let listbox: HTMLElement | undefined;
  return (
    <div
      tabIndex={0}
      style="display: grid; gap: var(--msui-space-2); width: 420px; outline: none;"
      ref={(el: HTMLElement) => onCleanup(installTooltips(el))}
      onKeyDown={(e) => {
        if (list.fromKey(e) || manager.handleKey(e)) e.preventDefault();
      }}
    >
      <div
        role="listbox"
        aria-multiselectable="true"
        aria-label="Files"
        tabIndex={-1}
        style="display: grid;"
        ref={(el: HTMLElement) => (listbox = el)}
      >
        <For each={Items}>
          {(item) => {
            const row = (
              <div
                role="option"
                class="msui-control"
                style="justify-content: start; border-radius: 0;"
                onClick={(e) => list.fromPointer(e, item.id)}
              >
                {item.kind === 'folder' ? `${item.name}/` : item.name}
              </div>
            ) as HTMLElement;
            watch([selection], () => {
              const on = selection.value.has(item.id);
              setAttr(row, 'aria-selected', String(on));
              row.style.background = on ? 'var(--msui-control-active)' : '';
            });
            return row;
          }}
        </For>
      </div>
      <div style="display: flex; justify-content: flex-end; min-height: var(--msui-header);">
        <SelectionBar
          count={count}
          {...(props.words ? { label } : {})}
          focus={() => log.set(`Focus: ${count.value}`)}
          clear={() => port.clear()}
          // its ✕ by keyboard gives the focus back to the list it acts on (status §2)
          returnFocus={() => listbox}
          {...(props.narrow
            ? {
                kinds,
                narrow: (id: string) =>
                  port.set(
                    picked()
                      .filter((i) => i.kind === id)
                      .map((i) => i.id),
                  ),
              }
            : {})}
          actions={actions}
          onMore={(anchor, { side, keyboard }) => {
            const open = side === 'above' ? openMenuAbove : openMenuBelow;
            open(
              anchor.parentElement ?? anchor,
              anchor,
              commandItems(manager, ['compare', 'remove']).map((i) => ({
                id: i.id,
                label: i.label,
                ...(i.icon ? { icon: i.icon } : {}),
                ...(i.disabled ? { disabled: i.disabled } : {}),
                run: i.run,
              })),
              undefined,
              // from the keyboard its first row ringed (context-menu §3)
              { pointer: !keyboard },
            );
          }}
        />
      </div>
      <p style="margin: 0; min-height: 1lh; color: var(--msui-text-muted);">{log}</p>
    </div>
  );
}
