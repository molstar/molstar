/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The find stories' stage (commands §5.6): two stand-in sources, the menu opened through a real `CommandManager`'s
// keymap.

import { State } from '@molstar/core/reactive';
import { CommandManager } from '../../manager.js';
import { onCleanup, Show } from '../../../dom/index.js';
import { openMenu } from '../../../components/context-menu/context-menu.js';
import { installTooltips } from '../../../components/tooltip/tooltip.js';
import { CommandMenu, type CommandMenuFind, type FindAnswer, type FindGroup, type FindScope } from '../command-menu.js';

const Files = ['README.md', 'notes.txt', 'main.ts', 'util.ts', 'parse.ts', 'render.ts', 'style.css', 'index.html'];
const Folders = ['docs', 'source', 'tests', 'assets'];
const has = (text: string, q: string) => text.toLowerCase().includes(q.toLowerCase());

interface Kind {
  /** The sources answer in the command list too. */
  listed?: boolean;
  /** How long the symbols take, ms. */
  ms?: number;
  /** A third source, which fails. */
  failing?: boolean;
}

function find(say: (s: string) => void, { listed = false, ms = 250, failing = false }: Kind): CommandMenuFind {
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
        listed,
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
        listed,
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
      ...(failing
        ? [{ id: 'web', title: 'Web', listed, search: () => Promise.reject(new Error('The server did not answer.')) }]
        : []),
    ],
    pick: (a, s) => say(`Picked ${a.label} (${s.title})`),
    menu: (a, anchor) => {
      openMenu({ below: anchor }, [
        { id: 'open', label: `Open ${a.label}`, run: () => say(`Open ${a.label}`) },
        { id: 'copy', label: 'Copy the name', run: () => say(`Copied ${a.label}`) },
      ]);
    },
  };
}

const stage =
  'position: relative; height: 480px; width: 560px; border-radius: var(--msui-radius-lg); background: var(--msui-surface); overflow: hidden; outline: none;';

/**
 * A stage whose keys go to a real keymap: ⌘K opens the commands, ⌘P find; `open` the mode it starts in. Find is a
 * command of the menu too: picked there, the menu stays and goes to find (`findMode`, a state).
 */
export function FindStage(props: { open?: 'commands' | 'find'; initial?: string } & Kind) {
  const log = new State('');
  const open = new State<{ initial?: string } | undefined>(
    props.open ? { ...(props.initial !== undefined ? { initial: props.initial } : {}) } : undefined,
  );
  const mode = new State<FindScope | undefined>(props.open === 'find' ? true : undefined);
  const show = (at: FindScope | undefined) => {
    mode.set(at);
    if (!open.value) open.set({});
    return {};
  };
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
      run: () => show(undefined),
    },
    {
      id: 'find.open',
      title: 'Find',
      category: 'Menu',
      icon: 'search',
      shortcut: { key: 'p', mod: true },
      run: () => show(true),
    },
    ...['Read a file', 'Render the notes', 'Parse again', 'Reset the view'].map((title) => ({
      id: title,
      title,
      category: 'Sample',
      run: () => (log.set(title), {}),
    })),
  ]);
  const sources = find((s) => log.set(s), props);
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
            findMode={mode}
            {...(o.initial !== undefined ? { initial: o.initial } : {})}
          />
        )}
      </Show>
    </div>
  );
}
