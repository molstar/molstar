/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Design mock: Help (views.md, Help; commands.md, Keys; ux-principles.md 3 and 8; F-CMD-12 to 14). `@molstar/ui`'s own
// `HelpView` over a `KeysModel` on a command manager with Struct*-named stand-in commands: the viewer's Help is that view
// with the app's prose (Basics, links that run commands) and the canvas bindings. Fake data, crude on purpose; deleted
// when the built view lands.

import { derive, State } from '@molstar/core/reactive';
import { HelpView, type InputBindingGroup } from '@molstar/ui/commands/help-view';
import { chordKeys, formatChord, isMac } from '@molstar/ui/commands/keys';
import { type InputBinding, KeysModel } from '@molstar/ui/commands/keys-model';
import { CommandManager } from '@molstar/ui/commands/manager';
import type { CommandDefinition, KeyChord } from '@molstar/ui/commands/types';
import { Button } from '@molstar/ui/components/button/button';
import { Icon } from '@molstar/ui/components/icon/icon';
import { Markdown, type MarkdownHost } from '@molstar/ui/components/markdown/markdown';
import { TextInput } from '@molstar/ui/components/text-input/text-input';
import { installTooltips } from '@molstar/ui/components/tooltip/tooltip';
import { ScrollArea } from '@molstar/ui/components/scroll-area/scroll-area';
import { type Child, domView, onCleanup, Show, watch } from '@molstar/ui/dom';
import { ShellModel, type ShellViewDef } from '@molstar/ui/shell/shell-model';
import { ViewEmpty, ViewFrame, ViewHeading, ViewToolbar } from '@molstar/ui/shell/view-frame';
import { StatusLine } from '@molstar/ui/status/status-line';
import { StatusModel } from '@molstar/ui/status/status-model';
import { FakeStructPlugin } from '../../support/fake-plugin.js';
import { MockFrame } from '../../support/mock-frame.js';

type Ctx = object;

interface KeyedCommand {
  id: string;
  title: string;
  /** The area: what the command is about (the menu's category). */
  category: string;
  shortcut?: KeyChord;
  scope?: string;
}

/** The commands with a default key (commands.md, Keys: Defaults) and some without, named as commands.md names them. */
const commandList: readonly KeyedCommand[] = [
  { id: 'history.undo', title: 'Undo', category: 'History', shortcut: { key: 'z', mod: true } },
  { id: 'history.redo', title: 'Redo', category: 'History', shortcut: { key: 'z', mod: true, shift: true } },
  { id: 'help.show', title: 'Show Help', category: 'View', shortcut: { key: '?' } },
  { id: 'session.save', title: 'Save the session', category: 'Session', shortcut: { key: 's', mod: true } },
  { id: 'session.open', title: 'Open a session', category: 'Session', shortcut: { key: 'o', mod: true } },
  { id: 'view.open', title: 'Open the image export', category: 'Export', shortcut: { key: 'e', mod: true } },
  { id: 'tool.set', title: 'Measure', category: 'Tools', shortcut: { key: 'm' }, scope: 'canvas' },
  { id: 'camera.back', title: 'Back one camera step', category: 'Camera', shortcut: { key: 'b' }, scope: 'canvas' },
  { id: 'camera.frame', title: 'Frame the selection', category: 'Camera', shortcut: { key: 'f' }, scope: 'canvas' },
  { id: 'camera.reset', title: 'Reset the camera', category: 'Camera', shortcut: { key: 'r' }, scope: 'canvas' },
  {
    id: 'snapshot.previous',
    title: 'Previous snapshot',
    category: 'Snapshots',
    shortcut: { key: 'ArrowLeft' },
    scope: 'canvas',
  },
  {
    id: 'snapshot.next',
    title: 'Next snapshot',
    category: 'Snapshots',
    shortcut: { key: 'ArrowRight' },
    scope: 'canvas',
  },
  {
    id: 'selection.all',
    title: 'Select everything',
    category: 'Selection',
    shortcut: { key: 'a', mod: true },
    scope: 'canvas',
  },
  // No key by default: what "Give a key to…" offers.
  { id: 'selection.clear', title: 'Clear the selection', category: 'Selection' },
  { id: 'selection.previous', title: 'Restore the selection', category: 'Selection' },
  { id: 'focus.clear', title: 'Clear the focus', category: 'Camera' },
  { id: 'export.image', title: 'Export an image', category: 'Export' },
  { id: 'snapshot.play', title: 'Play the snapshots', category: 'Snapshots' },
];

/** The text a search reads: the command's title, its area and its key as shown. */
function haystack(title: string, category: string, chord: KeyChord | undefined): string {
  return `${title} ${category} ${chord ? formatChord(chord) : ''}`.toLowerCase();
}

/**
 * The keys Help lists, narrowed by the search text, and saved the way the drafts say a remap is kept: `settings.set`.
 * (gap: `HelpView` has no search and no areas, so the mock narrows the model's `listed`.)
 */
class MockKeys extends KeysModel<Ctx> {
  readonly #mock: HelpMock;

  constructor(manager: CommandManager<Ctx>, mock: HelpMock) {
    super(manager);
    this.#mock = mock;
    const all = this.listed;
    Object.defineProperty(this, 'listed', {
      value: derive([all, mock.query, this.recording], (list, q, rec) => {
        const text = q.trim().toLowerCase();
        if (!text) return list;
        return list.filter((c) => c.id === rec || haystack(c.title, c.category, manager.shortcut(c)).includes(text));
      }),
    });
  }

  override recorded(chord: KeyChord, id?: string): void {
    super.recorded(chord, id);
    this.#mock.saveKeys();
  }
  override clear(id: string): void {
    super.clear(id);
    this.#mock.saveKeys();
  }
  override reset(id: string): void {
    super.reset(id);
    this.#mock.saveKeys();
  }
  override resetAll(): void {
    super.resetAll();
    this.#mock.saveKeys();
  }
}

export interface HelpMockOptions {
  /** The person's remaps before the story starts (the keymap's user layer). */
  remap?: Record<string, KeyChord | null>;
  /** "Change keys" on. */
  editing?: boolean;
  /** The command waiting for its new key. */
  recording?: string;
  query?: string;
  width?: number;
}

/** The mock's whole state: the stand-in plugin, the command manager and the keys model over it, the stage's toasts. */
export class HelpMock {
  readonly plugin = new FakeStructPlugin();
  readonly status = new StatusModel();
  readonly manager: CommandManager<Ctx>;
  readonly keys: MockKeys;
  readonly query: State<string>;
  /** The last key the stage took: what it ran. */
  readonly last = new State<string | undefined>(undefined);
  readonly width: number;

  constructor(options: HelpMockOptions = {}) {
    this.width = options.width ?? 340;
    this.query = new State(options.query ?? '');
    for (const c of commandList) {
      if (!this.plugin.commands.has(c.id)) this.plugin.register(c.id, () => ({ ok: true, changed: false }));
    }
    this.plugin.register('settings.set', () => ({ ok: true, changed: true }));
    this.manager = new CommandManager<Ctx>({
      context: new State<Ctx>({}).asReadonly,
      formats: { get: () => undefined },
    });
    this.manager.register(
      commandList.map(
        (c): CommandDefinition<Ctx> => ({
          id: c.id,
          title: c.title,
          category: c.category,
          ...(c.shortcut ? { shortcut: c.shortcut } : {}),
          ...(c.scope ? { scope: c.scope } : {}),
          run: () => {
            this.run(c.id);
            return {};
          },
        }),
      ),
    );
    for (const [id, chord] of Object.entries(options.remap ?? {})) this.manager.keymap.remap(id, chord);
    this.keys = new MockKeys(this.manager, this);
    if (options.editing || options.recording) this.keys.setEditing(true);
    if (options.recording) this.keys.record(options.recording);
  }

  /** A command the person ran from a key or a link: one command, and its result said as a toast. */
  run(id: string, args: unknown = {}): void {
    const r = this.plugin.commands.run(id, args);
    const title = commandList.find((c) => c.id === id)?.title ?? id;
    this.last.set(`Last: ${title}`);
    this.status.post(title, r.ok ? 'success' : 'warning');
  }

  /** Keys are kept as a setting (commands.md: `settings.set`, keys: no undo step). */
  saveKeys(): void {
    this.plugin.commands.run('settings.set', { keys: this.manager.keymap.layers.value.user });
  }
}

// --- The canvas's own bindings (the engine's, interaction.md and ux-principles.md's matrix) ---

const modKey = () => (isMac() ? '⌘' : 'Ctrl');

function canvasBindings(): InputBindingGroup[] {
  const mod = modKey();
  return [
    {
      title: 'Camera',
      bindings: [
        { action: 'Rotate', input: ['Drag'], or: ['One finger'] },
        { action: 'Zoom', input: ['Wheel'], or: ['Pinch'] },
      ],
    },
    {
      title: 'Interact mode',
      bindings: [
        { action: 'Focus', input: ['Click'], or: ['Tap'] },
        { action: 'Add or remove from the selection', input: [mod, 'Click'] },
        { action: 'Extend the selection', input: ['Shift', 'Click'] },
        { action: 'Atom menu', input: ['Right click'], or: ['Press and hold'] },
      ],
    },
    {
      title: 'Select mode',
      bindings: [
        { action: 'Select', input: ['Click'], or: ['Tap'] },
        { action: 'Add or remove from the selection', input: [mod, 'Click'] },
        { action: 'Extend the selection', input: ['Shift', 'Click'] },
        { action: 'Focus', input: ['Double click'] },
        { action: 'Clear the selection', input: ['Click on empty space'] },
        { action: 'Atom menu', input: ['Right click'], or: ['Press and hold'] },
      ],
    },
  ];
}

function globalKeys(): InputBinding[] {
  return [
    {
      action: 'Open the command menu',
      input: chordKeys({ key: 'k', mod: true }),
      or: chordKeys({ key: 'p', mod: true, shift: true }),
    },
    { action: 'Close the innermost thing, then clear the selection', input: ['Esc'] },
    { action: 'Next control', input: ['Tab'], or: ['Shift', 'Tab'] },
  ];
}

const bindingText = (b: InputBinding) => `${b.action} ${b.input.join(' ')} ${(b.or ?? []).join(' ')}`.toLowerCase();

/** What the search keeps of the bindings: the groups whose title or bindings match. */
function narrow(groups: InputBindingGroup[], text: string): InputBindingGroup[] {
  if (!text) return groups;
  return groups
    .map((g) => ({
      title: g.title,
      bindings: g.title.toLowerCase().includes(text)
        ? g.bindings
        : g.bindings.filter((b) => bindingText(b).includes(text)),
    }))
    .filter((g) => g.bindings.length);
}

// --- Basics: Markdown whose links run commands (markdown.md: `!cmd=<id>&<param>=<text>`, "Help pages") ---

function basicsSource(): string {
  const menu = formatChord({ key: 'k', mod: true });
  return [
    '- **Load** a structure from [Home](!cmd=view.open&view=home), or drop a file on the canvas.',
    '- **Select** with [Select mode](!cmd=selection.set-mode&mode=select) on: click an atom or a residue.',
    '- **Focus** by double-clicking, or [focus the selection](!cmd=focus.set).',
    `- **Commands**: everything here is one; press ${menu} to find it.`,
    '- **Undo** your changes with [Undo](!cmd=history.undo) and [Redo](!cmd=history.redo).',
  ].join('\n');
}

function markdownHost(mock: HelpMock): MarkdownHost {
  return {
    link(href) {
      if (!href.startsWith('!cmd=')) return undefined;
      const params = new URLSearchParams(href.slice(1));
      const id = params.get('cmd') ?? '';
      params.delete('cmd');
      const args = Object.fromEntries(params);
      return (event) => {
        if (event === 'click') mock.run(id, args);
      };
    },
  };
}

function Basics(props: { mock: HelpMock }) {
  return (
    <>
      <ViewHeading>Basics</ViewHeading>
      <div class="msui-block">
        <Markdown source={basicsSource()} host={markdownHost(props.mock)} />
      </div>
    </>
  );
}

// --- The view ---

function HelpBody(props: { mock: HelpMock }) {
  const { mock } = props;
  // What a change of keys said, as a toast (the model's own live region speaks it too).
  let said = '';
  watch([mock.keys.said], () => {
    const text = mock.keys.said.value;
    if (text && text !== said) mock.status.post(text.trim(), 'success');
    said = text;
  });
  return (
    <>
      <ViewToolbar label="Help">
        <TextInput
          search
          value={mock.query}
          onInput={(v) => mock.query.set(v)}
          placeholder="Search keys and commands"
          aria-label="Search keys and commands"
        />
      </ViewToolbar>
      <ScrollArea edge>
        <Show when={derive(mock.query, (q) => ({ text: q.trim().toLowerCase() }))}>
          {({ text }) => {
            const bindings = narrow(canvasBindings(), text);
            const global = globalKeys();
            const nothing = text && !bindings.length && !mock.keys.listed.value.length;
            return nothing ? (
              <ViewEmpty
                action={
                  <Button size="sm" onClick={() => mock.query.set('')}>
                    Clear the search
                  </Button>
                }
              >
                No key or command matches.
              </ViewEmpty>
            ) : (
              <HelpView
                keys={mock.keys}
                bindings={bindings}
                global={global}
                intro={text ? undefined : () => <Basics mock={mock} />}
              />
            );
          }}
        </Show>
      </ScrollArea>
    </>
  );
}

/** Help in a view frame of its own shell, the way the viewer's panel holds it. */
function HelpPanel(props: { mock: HelpMock }) {
  const shell = new ShellModel();
  const def: ShellViewDef = {
    id: 'help-mock',
    title: 'Help',
    icon: 'circle-help',
    // `fill`: the body is a box the view fills, so the search stays above the scroll (gap: no head slot besides `fill`).
    fill: true,
    render: domView(() => <HelpBody mock={props.mock} />),
  };
  shell.registerViews([def]);
  return (
    <div
      ref={(el: HTMLElement) => onCleanup(installTooltips(el))}
      data-tip-edge="right"
      style={`width: ${props.mock.width}px; flex: none; display: flex; flex-direction: column; min-height: 0; background: var(--msui-surface); box-shadow: -1px 0 0 var(--msui-line);`}
    >
      <ViewFrame shell={shell} ref="help-mock" def={def} placement="docked" onClose={() => {}} />
    </div>
  );
}

/** The canvas stand-in: it takes the keys the viewer forwards, so a remap can be tried where it applies. */
function Stage(props: { mock: HelpMock }) {
  const { mock } = props;
  return (
    <div style="flex: 1; min-width: 0; position: relative; background: var(--msui-surface-sunken);">
      <div
        data-msui-scope="canvas"
        tabIndex={0}
        aria-label="Canvas stand-in: press a key here"
        style="position: absolute; inset: 0; display: grid; place-content: center; justify-items: center; gap: var(--msui-space-2); color: var(--msui-text-muted);"
      >
        <Icon name="keyboard" size={20} />
        <span>Click here, then press a key.</span>
        <span>{derive(mock.last, (l) => l ?? 'Keys run the commands in the strip below.')}</span>
      </div>
      <div style="position: absolute; left: var(--msui-space-3); bottom: var(--msui-space-3);" data-mock="status">
        <StatusLine status={mock.status} />
      </div>
    </div>
  );
}

/** A story's whole mock: Help beside the stage that takes keys, the commands strip and the notes under it. */
export function HelpMockView(props: HelpMockOptions & { notes: readonly string[]; height?: string }): Child {
  const mock = new HelpMock(props);
  onCleanup(() => mock.manager.retire());
  return (
    <MockFrame plugin={mock.plugin} notes={props.notes} height={props.height ?? '760px'}>
      <div
        style="display: flex; flex: 1; min-width: 0;"
        onKeyDown={(e: KeyboardEvent) => {
          if (mock.manager.handleKey(e)) e.preventDefault();
        }}
      >
        <HelpPanel mock={mock} />
        <Stage mock={mock} />
      </div>
    </MockFrame>
  );
}
