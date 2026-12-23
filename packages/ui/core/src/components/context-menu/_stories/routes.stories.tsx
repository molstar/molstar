/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { MenuItem } from '../context-menu.js';
import { derive, State } from '@molstar/core/reactive';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Note, page, story, ThemePair } from '../../../_stories/support.js';
import { CommandManager } from '../../../commands/manager.js';
import type { CommandDefinition } from '../../../commands/types.js';
import type { KeyChord } from '../../../keys/keys.js';
import { For, onCleanup } from '../../../dom/index.js';
import { ListSelection } from '../../selection/list-selection.js';
import { RowMore } from '../../view/row-more.js';
import { installTooltips } from '../../tooltip/tooltip.js';
import { installMenuPress } from '../context-menu.js';
import { installMenuRoutes, type MenuFound } from '../menu-routes.js';
import { ContextMenus, type MenuPath } from '../routes.js';

// One context menu by the kind of the thing (context-menu §3), the built twin of `Design/Mocks/Selection`'s menus: a
// row, a legend entry and a stand-in canvas open the same menu; nine rows and More…; widen and narrow along a path; the
// selection's menu; a hold on touch. Every row is a command's (an action that names it): its key is the keymap's, and the key
// runs it here too (`handleKey`), on the thing focused or hovered.

const meta: Meta = { title: 'Components/Context menu/By kind' };
export default meta;

/** A thing of the demo: a folder, a file in it, a shape of a file (the canvas's). */
interface Thing {
  readonly kind: 'folder' | 'file' | 'shape';
  readonly id: string;
  readonly name: string;
  readonly parent?: string;
}

const Things: readonly Thing[] = [
  { kind: 'folder', id: 'docs', name: 'docs' },
  { kind: 'file', id: 'plan', name: 'plan.txt', parent: 'docs' },
  { kind: 'file', id: 'notes', name: 'notes.txt', parent: 'docs' },
  { kind: 'folder', id: 'archive', name: 'archive' },
  { kind: 'file', id: 'old', name: 'old.txt', parent: 'archive' },
  { kind: 'shape', id: 'plan#0', name: 'circle', parent: 'plan' },
  { kind: 'shape', id: 'notes#0', name: 'square', parent: 'notes' },
  { kind: 'shape', id: 'old#0', name: 'triangle', parent: 'old' },
];
const byId = new Map(Things.map((t) => [t.id, t]));
const pathOf = (t: Thing): Thing[] => {
  const up = t.parent ? byId.get(t.parent) : undefined;
  return up ? [...pathOf(up), t] : [t];
};
const inArchive = (t: Thing) => pathOf(t)[0].id === 'archive';

interface Ctx {
  /** The thing a key or a row acts on: the menu's, else the one focused or hovered. */
  readonly target: Thing | undefined;
  readonly selection: ReadonlySet<string>;
}

/** The demo's app: its selection, its commands (keys through the keymap) and its menus by kind. */
function demo() {
  const selected = new State<ReadonlySet<string>>(new Set());
  const target = new State<Thing | undefined>(undefined);
  const context = derive([target, selected], (t, s) => ({ target: t, selection: s }) as Ctx);
  const manager = new CommandManager<Ctx>({ context, formats: { get: () => undefined } });
  const log = new State<readonly string[]>([]);
  const say = (line: string) => log.set([line, ...log.value].slice(0, 6));
  const name = (c: Ctx) => c.target?.name ?? 'nothing';
  const cmd = (
    id: string,
    title: string,
    shortcut?: KeyChord,
    extra: Partial<CommandDefinition<Ctx>> = {},
  ): CommandDefinition<Ctx> => ({
    id,
    title,
    category: 'Demo',
    ...(shortcut ? { shortcut } : {}),
    run: (_args, c) => {
      say(`${title}: ${name(c)}`);
      return {};
    },
    ...extra,
  });
  const writable = (c: Ctx) => !c.target || !inArchive(c.target) || 'Archived items are read-only';
  const count = (c: Ctx) => c.selection.size;
  manager.register([
    cmd('open', 'Open', { key: 'Enter' }),
    cmd('open-tab', 'Open in a new tab'),
    cmd('rename', 'Rename', { key: 'F2' }, { when: writable }),
    cmd('share', 'Share'),
    cmd('duplicate', 'Duplicate', { key: 'd', mod: true }),
    cmd('copy-path', 'Copy path'),
    cmd('move', 'Move to…', undefined, { when: writable }),
    cmd('archive', 'Archive', undefined, { when: (c) => !c.target || !inArchive(c.target) || 'Already archived' }),
    cmd('properties', 'Properties', { key: 'i', mod: true }),
    cmd('compress', 'Compress'),
    cmd('export', 'Export…'),
    cmd('delete', 'Delete', { key: 'Backspace', mod: true }, { icon: 'trash-2', when: writable }),
    cmd('new-file', 'New file', undefined, { when: writable }),
    cmd('recolor', 'Recolor'),
    cmd('front', 'Bring to front'),
    cmd('select-file', 'Select its file', undefined, {
      run: (_a, c) => {
        if (c.target?.parent) selected.set(new Set([c.target.parent]));
        return {};
      },
    }),
    cmd('sel.archive', 'Archive the selection', undefined, {
      run: (_a, c) => {
        say(`Archive ${count(c)} items`);
        return {};
      },
    }),
    cmd('sel.compare', 'Compare', undefined, { when: (c) => count(c) === 2 || 'Pick exactly two items' }),
    cmd(
      'sel.clear',
      'Clear the selection',
      { key: 'Escape' },
      {
        when: (c) => count(c) > 0 || 'Nothing selected',
        run: () => {
          selected.set(new Set());
          return {};
        },
      },
    ),
  ]);

  const menus = new ContextMenus<Thing>({
    source: manager,
    kindOf: (t) => t.kind,
    inSelection: (t) => selected.value.size > 0 && pathOf(t).some((s) => selected.value.has(s.id)),
    selectionKind: 'selection',
  });
  // the rows act on the thing the menu is for
  // a menu's rows for a thing: built and run with it as the target (a menu built to check a step changes nothing)
  const itemsFor = (t: Thing | undefined, ids: readonly string[]) => {
    const was = target.value;
    target.set(t);
    const items = ids.map((command): MenuItem => {
      const now = manager.resolve({ command })!;
      const run = () => {
        target.set(t);
        now.run!();
      };
      return { ...now, id: command, run };
    });
    target.set(was);
    return items;
  };
  const rows = (ids: readonly string[]) => (t: Thing) => itemsFor(t, ids);
  const steps = (t: Thing): MenuPath<Thing> => ({
    steps: pathOf(t).map((s) => ({ level: s.kind, id: s.id, label: s.name })),
    at: pathOf(t).length - 1,
    target: (s) => byId.get(s.id),
  });
  const title = (t: Thing) =>
    pathOf(t)
      .map((s) => s.name)
      .join(' › ');
  menus.route('file', {
    rows: rows(['open', 'open-tab', 'rename', 'duplicate', 'copy-path', 'move', 'archive', 'properties']),
    more: rows(['compress', 'export', 'delete']),
    title,
    steps,
  });
  // another part's row into the same kind, after a named row: the ninth row
  menus.contribute('file', { rows: () => [{ id: 'share', command: 'share' }], after: 'rename' });
  menus.route('folder', {
    rows: rows(['new-file', 'rename', 'duplicate', 'copy-path', 'properties', 'delete']),
    title,
    steps,
  });
  menus.route('shape', { rows: rows(['select-file', 'recolor', 'front', 'duplicate', 'delete']), title, steps });
  menus.route('selection', {
    rows: () => itemsFor(undefined, ['sel.archive', 'duplicate', 'sel.compare', 'copy-path', 'sel.clear']),
    title: () => `${selected.value.size} items selected`,
  });
  manager.outcomes.subscribe((o) => {
    if (o.kind === 'blocked') say(`${o.command.title}: ${o.message}`);
  });
  return { selected, target, manager, menus, log };
}

type Demo = ReturnType<typeof demo>;

const box =
  'display: grid; grid-template-columns: 180px 120px 200px; gap: var(--msui-space-3); align-items: start; padding: var(--msui-space-3);';
const part =
  'display: grid; align-content: start; gap: 1px; padding: var(--msui-space-1); border-radius: var(--msui-radius-md); background: var(--msui-surface);';
const rowStyle =
  'display: flex; align-items: center; gap: var(--msui-space-1); height: var(--msui-row); padding-inline: var(--msui-inner); border-radius: var(--msui-radius-md);';

/** The thing under an event: a `data-thing` element's. */
const find = (from: EventTarget | null): MenuFound<Thing> | undefined => {
  const el = (from as Element | null)?.closest?.<HTMLElement>('[data-thing]');
  const t = el && byId.get(el.dataset.thing!);
  return t && el ? { target: t, anchor: el } : undefined;
};

/** The bench: a list (rows with ⋯), a legend and a stand-in canvas, one route listener on all three. */
function Bench(props: { demo: Demo; hold?: boolean }) {
  const { selected, target, manager, menus, log } = props.demo;
  const list = Things.filter((t) => t.kind !== 'shape');
  const selection = new ListSelection<string>({
    port: { value: selected, set: (keys) => selected.set(new Set(keys)), clear: () => selected.set(new Set()) },
    rows: () => list.map((t) => t.id),
  });
  const lit = (t: Thing) => derive(selected, (s) => (s.has(t.id) ? 'var(--msui-control-active)' : 'transparent'));
  const point = (t: Thing) => ({
    'data-thing': t.id,
    onPointerEnter: () => target.set(t),
    onFocus: () => target.set(t),
  });
  return (
    <div
      ref={(el: HTMLElement) => {
        onCleanup(installTooltips(el));
        onCleanup(installMenuPress(el));
        onCleanup(installMenuRoutes(el, menus, find, { hold: props.hold }));
      }}
      onKeyDown={(e: KeyboardEvent) => {
        if (manager.handleKey(e)) e.preventDefault();
      }}
    >
      <div style={box}>
        <div style={part} role="listbox" aria-label="Files" aria-multiselectable="true">
          <For each={list}>
            {(t) => (
              <div
                role="option"
                tabIndex={0}
                aria-selected={derive(selected, (s) => String(s.has(t.id)))}
                style={derive(
                  lit(t),
                  (bg) => `${rowStyle} background: ${bg}; padding-inline-start: ${t.parent ? 20 : 8}px;`,
                )}
                onClick={(e: MouseEvent) => selection.fromPointer(e, t.id)}
                {...point(t)}
              >
                <span style="flex: 1;">{t.name}</span>
                <RowMore label={`More for ${t.name}`} menu={{ menus, target: t }} />
              </div>
            )}
          </For>
        </div>
        <div style={part} aria-label="Legend" role="list">
          <For each={Things.filter((t) => t.kind === 'file')}>
            {(t) => (
              <div role="listitem" tabIndex={0} style={rowStyle} {...point(t)}>
                ● {t.name}
              </div>
            )}
          </For>
        </div>
        <div
          role="img"
          aria-label="Stand-in canvas"
          style="position: relative; height: 160px; border-radius: var(--msui-radius-md); background: var(--msui-surface-sunken);"
        >
          <For each={Things.filter((t) => t.kind === 'shape')}>
            {(t, i) => (
              <div
                tabIndex={0}
                title={t.name}
                style={derive(
                  lit(byId.get(t.parent!)!),
                  (bg) =>
                    `position: absolute; left: ${20 + i.value * 60}px; top: ${30 + i.value * 30}px; width: 44px; height: 44px; border-radius: ${t.name === 'circle' ? '50%' : '4px'}; background: var(--msui-accent); outline: 3px solid ${bg};`,
                )}
                {...point(t)}
              />
            )}
          </For>
        </div>
      </div>
      <ul style="margin: 0; padding: 0 var(--msui-space-4); color: var(--msui-text-muted); list-style: none;">
        <For each={log}>{(line) => <li>{line}</li>}</For>
      </ul>
    </div>
  );
}

/**
 * The same menu on a row, a legend entry and a canvas shape: right-click any (or the menu key, Shift+F10, on a focused
 * one), or press a row's ⋯. A file's menu has nine rows (Share is another part's, after Rename) and More… for the rest.
 * Its title row names the thing by its path; ↑ ↓ in it, or Alt+↑ ↓ while it is open, widen and narrow at the same point.
 * Click a row to select it, ⌘/Ctrl+click for more: on a selected thing (a shape of a selected file too) the menu is
 * the selection's. The keys shown run here as well, through the keymap, on the thing hovered or focused: ⌘/Ctrl+D,
 * ⌘/Ctrl+I anywhere; a plain key (F2, Enter) on a legend entry or a shape, not on a list's row, which keeps its keys.
 */
export const ByKind: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <Note>Right-click a row, a legend entry or a shape; Alt+↑ ↓ while the menu is open.</Note>
        <ThemePair children={() => <Bench demo={demo()} />} />
      </div>
    )),
};

/** A held press opens the menu too: on touch always, here on a mouse as well (`hold`); the click it ends picks nothing. */
export const Hold: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <Note>Press and hold a row, a legend entry or a shape for half a second.</Note>
        <Bench demo={demo()} hold />
      </div>
    )),
};
