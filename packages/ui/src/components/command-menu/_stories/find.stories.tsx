/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Note, page, story, ThemePair } from '../../../_stories/support.js';
import { CommandManager } from '../../../commands/manager.js';
import { onCleanup, Show } from '../../../dom/index.js';
import { openContextMenu } from '../../context-menu/context-menu.js';
import { installTooltips } from '../../tooltip/tooltip.js';
import { CommandMenu, type CommandMenuFind, type FindAnswer, type FindGroup } from '../command-menu.js';

/**
 * Find in the command menu (commands §5.6): two stand-in sources, Files (`/`, answers at once) and Symbols (`@`, a
 * moment later, grouped into functions and types, cancelled by the next query). The menu opens through the keymap of
 * a real `CommandManager` (`handleKey`): ⌘/Ctrl+K the commands, ⌘/Ctrl+P find in every source.
 */
const meta: Meta = { title: 'Components/Command menu/Find' };
export default meta;

const Files = ['README.md', 'notes.txt', 'main.ts', 'util.ts', 'parse.ts', 'render.ts', 'style.css', 'index.html'];
const Folders = ['docs', 'source', 'tests', 'assets'];
const has = (text: string, q: string) => text.toLowerCase().includes(q.toLowerCase());

function find(say: (s: string) => void, ms = 250): CommandMenuFind {
  const symbols = Files.flatMap((f) => {
    const stem = f.replace(/\.[^.]+$/, '');
    return [`parse_${stem}`, `render_${stem}`, `Read${stem[0].toUpperCase()}${stem.slice(1)}`];
  });
  return {
    sources: [
      {
        id: 'files',
        title: 'Files',
        prefix: '/',
        hint: 'A file or folder by its name.',
        search: (q) => ({
          answers: [
            ...Folders.filter((f) => has(f, q)).map((f) => ({
              id: f,
              label: f,
              detail: 'folder',
              icon: 'folder-open' as const,
            })),
            ...Files.filter((f) => has(f, q)).map((f) => ({ id: f, label: f, detail: 'file', icon: 'file' as const })),
          ],
        }),
      },
      {
        id: 'symbols',
        title: 'Symbols',
        prefix: '@',
        hint: 'A symbol by its name; “(” starts a signature (not yet).',
        check: (q) => (q.includes('(') ? 'Signatures are not supported: type a name.' : undefined),
        search: (q, signal) =>
          new Promise<readonly FindGroup[]>((resolve) => {
            const t = setTimeout(() => {
              const hits = symbols.filter((s) => has(s, q));
              const answer = (s: string): FindAnswer => ({ id: s, label: s, icon: 'file-code' });
              resolve([
                { id: 'fn', title: 'Functions', answers: hits.filter((s) => /^[a-z]/.test(s)).map(answer) },
                { id: 'type', title: 'Types', answers: hits.filter((s) => /^[A-Z]/.test(s)).map(answer) },
              ]);
            }, ms);
            signal.addEventListener('abort', () => clearTimeout(t));
          }),
      },
    ],
    pick: (a, s) => say(`Picked ${a.label} (${s.title})`),
    menu: (a, anchor) => {
      const r = anchor.getBoundingClientRect();
      openContextMenu(anchor.closest('[role=dialog]') as HTMLElement, { x: r.left, y: r.bottom + 2 }, [
        { id: 'open', label: `Open ${a.label}`, run: () => say(`Open ${a.label}`) },
        { id: 'copy', label: 'Copy the name', run: () => say(`Copied ${a.label}`) },
      ]);
    },
  };
}

const stage =
  'position: relative; height: 480px; width: 560px; border-radius: var(--msui-radius-lg); background: var(--msui-surface); overflow: hidden; outline: none;';

/** A stage whose keys go to a real keymap: ⌘K opens the commands, ⌘P find; `open` the mode it starts in. */
export function FindStage(props: { open?: 'commands' | 'find'; initial?: string }) {
  const log = new State('');
  const open = new State<{ mode: 'commands' | 'find'; initial?: string } | undefined>(
    props.open ? { mode: props.open, ...(props.initial !== undefined ? { initial: props.initial } : {}) } : undefined,
  );
  const manager = new CommandManager<object>({
    context: new State<object>({}).asReadonly,
    formats: { get: () => undefined },
  });
  manager.register([
    {
      id: 'menu.open',
      title: 'Commands',
      category: 'Menu',
      shortcut: { key: 'k', mod: true },
      run: () => {
        open.set({ mode: 'commands' });
        return {};
      },
    },
    {
      id: 'find.open',
      title: 'Find',
      category: 'Menu',
      icon: 'search',
      shortcut: { key: 'p', mod: true },
      run: () => {
        open.set({ mode: 'find' });
        return {};
      },
    },
  ]);
  const sources = find((s) => log.set(s));
  return (
    <div
      tabIndex={0}
      style={stage}
      ref={(el: HTMLElement) => onCleanup(installTooltips(el))}
      onKeyDown={(e) => {
        if (!open.value && manager.handleKey(e)) e.preventDefault();
      }}
    >
      <p style="margin: var(--msui-space-3); color: var(--msui-text-muted);">
        Focus here: ⌘/Ctrl+K commands (type / or @), ⌘/Ctrl+P find. {log}
      </p>
      <Show when={open}>
        {(o) => (
          <CommandMenu
            manager={manager}
            onClose={() => open.set(undefined)}
            find={sources}
            {...(o.mode === 'find' ? { findMode: true as const } : {})}
            {...(o.initial !== undefined ? { initial: o.initial } : {})}
          />
        )}
      </Show>
    </div>
  );
}

/** A prefix typed in the commands: Files alone (`/`), answers under one caption with its count. */
export const ByPrefix: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <Note>“/” finds files, “@” symbols; ⌫ on an empty box goes back to the commands; ⇧F10 or ⋯ a row’s menu.</Note>
        <ThemePair children={() => <FindStage open="commands" initial="/s" />} />
      </div>
    )),
};

/** Opened for find (⌘P): every source, a caption per source or group, eight a group then Show all; Searching… said. */
export const EverySource: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <ThemePair children={() => <FindStage open="find" initial="e" />} />
      </div>
    )),
};

/** The query's parse error under the box (a source's `check`), no search run. */
export const ParseError: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <ThemePair children={() => <FindStage open="commands" initial="@parse(" />} />
      </div>
    )),
};
