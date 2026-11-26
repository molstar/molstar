/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Design mock: Help (views.md, Help; commands.md, Keys; ux-principles.md 3 and 8; F-CMD-12 to 14). `@molstar/ui`'s own
// `HelpView` over a `KeysModel` on the real plugin's command manager (its commands, its keymap: the defaults the
// plugin ships): the viewer's Help is that view with the app's prose (Basics, links that run commands) and the canvas
// bindings. Crude on purpose; deleted when the built view lands.

import { derive, State } from '@molstar/core/reactive';
import { HelpView, type InputBindingGroup } from '@molstar/ui/commands/help-view';
import { chordId, chordKeys, formatChord, isMac } from '@molstar/ui/commands/keys';
import { type InputBinding, KeysModel } from '@molstar/ui/commands/keys-model';
import type { CommandManager } from '@molstar/ui/commands/manager';
import type { KeyChord } from '@molstar/ui/commands/types';
import { Button } from '@molstar/ui/components/button/button';
import { Icon } from '@molstar/ui/components/icon/icon';
import { Markdown, type MarkdownHost } from '@molstar/ui/components/markdown/markdown';
import { TextInput } from '@molstar/ui/components/text-input/text-input';
import { ScrollArea } from '@molstar/ui/components/scroll-area/scroll-area';
import { type Child, domView, Show, watch } from '@molstar/ui/dom';
import { ShellModel, type ShellViewDef } from '@molstar/ui/shell/shell-model';
import { ViewEmpty, ViewFrame, ViewHeading, ViewToolbar } from '@molstar/ui/shell/view-frame';
import { StatusLine } from '@molstar/ui/status/status-line';
import { StatusModel } from '@molstar/ui/status/status-model';
import { chordOfId } from '@molstar/struct-plugin/features/keys/keymap';
import type { RealPlugin } from '../../support/real-plugin.js';
import { RealMockFrame } from '../../support/real-mock.js';
import { Docked } from '../../support/docked.js';

type Ctx = object;

/** The text a search reads: the command's title, its area and its key as shown. */
function haystack(title: string, category: string, chord: KeyChord | undefined): string {
  return `${title} ${category} ${chord ? formatChord(chord) : ''}`.toLowerCase();
}

/**
 * The keys Help lists, narrowed by the search text.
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

/** The mock's whole state: the real plugin, the keys model over its command manager, the stage's toasts. */
export class HelpMock {
  readonly status = new StatusModel();
  readonly manager: CommandManager<Ctx>;
  readonly keys: MockKeys;
  readonly query: State<string>;
  /** The last key the stage took: what it ran. */
  readonly last = new State<string | undefined>(undefined);
  readonly width: number;

  constructor(
    readonly real: RealPlugin,
    options: HelpMockOptions = {},
  ) {
    this.width = options.width ?? 340;
    this.query = new State(options.query ?? '');
    // The plugin's own manager: its commands and the keymap it gives (its defaults under the person's remaps).
    this.manager = real.plugin.commands as unknown as CommandManager<Ctx>;
    // The person's layer starts from the plugin's own table (its keys behavior: a kept remap, a host's update), then
    // the story's remaps, so a saved table never drops what the plugin already holds.
    const held = real.plugin.models.behaviors.value.find((b) => b.id === 'core.behavior.keys')?.params as
      | { table?: Record<string, string | readonly string[] | null> }
      | undefined;
    for (const [id, keys] of Object.entries(held?.table ?? {})) {
      const first = typeof keys === 'string' ? keys : keys?.[0];
      this.manager.keymap.remap(id, first ? chordOfId(first) : null);
    }
    for (const [id, chord] of Object.entries(options.remap ?? {})) this.manager.keymap.remap(id, chord);
    if (options.remap) this.saveKeys();
    this.#heard = real.plugin.events.command.subscribe((e) => {
      if (e.origin !== 'person' || e.id.startsWith('behavior.')) return;
      const title = this.manager.get(e.id)?.title ?? e.id;
      this.last.set(`Last: ${title}`);
      this.status.post(e.result.ok ? title : `${title}: ${e.result.message}`, e.result.ok ? 'success' : 'warning');
    });
    this.keys = new MockKeys(this.manager, this);
    if (options.editing || options.recording) this.keys.setEditing(true);
    if (options.recording) this.keys.record(options.recording);
  }

  /** A command the person ran from a link: one command, said as a toast like a key's (`#heard`). */
  async run(id: string, args: object = {}): Promise<void> {
    await this.real.surface.commands.run(id, args);
  }

  dispose(): void {
    this.#disposed = true;
    this.#heard.unsubscribe();
    this.keys.cancel();
    this.manager.keymap.resetAll();
  }

  /** Every command the person ran (a key, a link): its result said as a toast, the last one named on the stage. */
  readonly #heard;
  #saving: Promise<void> = Promise.resolve();
  #disposed = false;

  /**
   * Keys are kept in the plugin's keys behavior (plugin › Keys): the person's whole user layer as its table, origin
   * `person` (the keymap `KeysModel` changed shows it already; the plugin's key input runs from this table). A reset
   * of the behavior first, so a key put back drops out of the table.
   */
  saveKeys(): void {
    if (this.#disposed) return;
    const user = this.manager.keymap.layers.value.user;
    const table = Object.fromEntries(Object.entries(user).map(([id, c]) => [id, c ? chordId(c) : null]));
    const run = this.real.surface.commands.run;
    // One chain: a later save waits for the earlier one, so two quick remaps never interleave (the last table wins).
    this.#saving = this.#saving
      .then(async () => {
        if (this.#disposed) return;
        await run('behavior.reset', { id: 'core.behavior.keys' });
        if (Object.keys(table).length && !this.#disposed)
          await run('behavior.update', { id: 'core.behavior.keys', params: { table } });
      })
      .catch((e) => console.error('Saving the keys failed', e));
  }

  /** The saves so far (a test waits on it). */
  get saved(): Promise<void> {
    return this.#saving;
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
        if (event === 'click') void mock.run(id, args);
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
    <Docked width={props.mock.width}>
      <ViewFrame shell={shell} ref="help-mock" def={def} placement="docked" onClose={() => {}} />
    </Docked>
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
        style="position: absolute; inset: 0; display: grid; grid-template-columns: minmax(0, 1fr); align-content: center; justify-items: center; gap: var(--msui-space-2); overflow: hidden; overflow-wrap: anywhere; text-align: center; color: var(--msui-text-muted);"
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
  return (
    <RealMockFrame<HelpMock>
      notes={props.notes}
      height={props.height ?? '760px'}
      make={async (real) => {
        // A scene to act on: the canvas keys (frame, reset) are available once a structure is loaded.
        await real.loadFixture('1crn.cif');
        await real.plugin.settle();
        return new HelpMock(real, props);
      }}
      dispose={(mock) => mock.dispose()}
    >
      {(mock) => (
        <div
          style="display: flex; flex: 1; min-width: 0;"
          onKeyDown={(e: KeyboardEvent) => {
            if (mock.manager.handleKey(e)) e.preventDefault();
          }}
        >
          <Stage mock={mock} />
          <HelpPanel mock={mock} />
        </div>
      )}
    </RealMockFrame>
  );
}
