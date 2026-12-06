/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Note, page, story, ThemePair } from '../../_stories/support.js';
import { commandItems } from '../../commands/items.js';
import { CommandManager } from '../../commands/manager.js';
import { openMenuAbove, openMenuBelow } from '../../components/context-menu/context-menu.js';
import { installTooltips } from '../../components/tooltip/tooltip.js';
import { For, onCleanup, setAttr, watch } from '../../dom/index.js';
import { ListSelection } from '../../selection/list-selection.js';
import { SelectionBar } from '../selection-bar.js';

/**
 * The selection bar (status §2) over a stand-in list sharing one selection (`ListSelection`: click, Shift, Mod, Mod+A,
 * Escape). Its actions are commands of a real `CommandManager`, their keys run through its keymap (`handleKey`): ⌥C
 * Compare (exactly two), ⌫ Remove (no folder). Neutral stand-ins: files and folders.
 */
const meta: Meta = { title: 'Status/Selection bar' };
export default meta;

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

/** The bench of the stories (and their test): a list, the bar, a log. */
export function SelectionBench(props: { words?: boolean; narrow?: boolean }) {
  const selection = new State<ReadonlySet<string>>(new Set(['readme', 'notes']));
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
  return (
    <div
      tabIndex={0}
      style="display: grid; gap: var(--msui-space-2); width: 420px; outline: none;"
      ref={(el: HTMLElement) => onCleanup(installTooltips(el))}
      onKeyDown={(e) => {
        if (list.fromKey(e) || manager.handleKey(e)) e.preventDefault();
      }}
    >
      <div role="listbox" aria-multiselectable="true" aria-label="Files" style="display: grid;">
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

/** The default words ("2 items"), a press focuses, ✕ clears; Compare greyed with its reason until two are picked. */
export const Default: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <Note>
          Click a row, Shift+click (a range), Cmd/Ctrl+click (toggle), Cmd/Ctrl+A, Escape. Focus the list: ⌥C compares,
          ⌫ removes (each greyed with its reason in the bar while it cannot run). Nothing selected: no bar.
        </Note>
        <ThemePair children={() => <SelectionBench />} />
      </div>
    )),
};

/** The app's words for a mixed set, and a Narrow to per kind with its count (select a folder and a file). */
export const MixedKinds: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <Note>Shift+click from docs/ to main.ts: "4 selected: 2 files, 2 folders", Narrow to files or folders.</Note>
        <ThemePair children={() => <SelectionBench words narrow />} />
      </div>
    )),
};

/** One line on a narrow slot: the words cut first (whole on hover), the buttons never. */
export const Narrow: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <ThemePair
          children={() => (
            <div style="width: 220px; display: flex; overflow: hidden;">
              <SelectionBar
                count={new State(12)}
                label={new State('12 selected: 7 files, 5 folders')}
                clear={() => {}}
                focus={() => {}}
                onMore={() => {}}
              />
            </div>
          )}
        />
      </div>
    )),
};
