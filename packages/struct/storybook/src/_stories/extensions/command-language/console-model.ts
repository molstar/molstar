/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Command language mock's model (DOM-free, as the extension's `ConsoleModel`): the dialect, the draft, the
// transcript, the history of lines, the completion card; the stand-in commands (`script.run`, `script.console`,
// `view.open`) on the fake plugin, each run through `plugin.commands.run`; the stage's status line for the toasts (B9).

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import type { CommandManager } from '@molstar/ui/commands/manager';
import type { CommandMenuItem, CommandMenuPrefix } from '@molstar/ui/commands/types';
import { StatusModel } from '@molstar/ui/status/status-model';
import type { FakeStructPlugin } from '../../support/fake-plugin.js';
import { createMock, type MockContext } from '../../mocks/Commands/registry.js';
import {
  type Assist,
  assist,
  type ConsoleEntry,
  type Dialect,
  DialectNames,
  Dialects,
  dialectPrefix,
  type Inspection,
  inspect,
  run,
} from './console-data.js';

export interface ConsoleMockOptions {
  dialect?: Dialect;
  /** The transcript at start (the story's fixture). */
  entries?: readonly Omit<ConsoleEntry, 'id'>[];
  /** The draft at start. */
  draft?: string;
  /** The completion card at start: as typed, or the full list (Mod+I). */
  card?: 'typed' | 'asked';
  /** The picked completion row at start. */
  active?: number;
  /** The history of lines (↑/↓), oldest first. */
  history?: readonly string[];
  /** The person's default dialect for `!` (unset: `!`'s rows offer the choice). */
  bangDialect?: Dialect;
}

export class ConsoleMock {
  readonly plugin: FakeStructPlugin;
  readonly manager: CommandManager<MockContext>;
  readonly status = new StatusModel();
  readonly dialect: State<Dialect>;
  readonly draft: State<string>;
  readonly entries: State<readonly ConsoleEntry[]>;
  /** The card: none, while typing, or asked for (Mod+I); Esc closes it until the next keystroke. */
  readonly card: State<'off' | 'typed' | 'asked'>;
  /** The picked completion row (-1: none). */
  readonly active: State<number>;
  /** Asks the shell to open a view (the Console) and to scroll to an entry: set by the views. */
  readonly reveal = new State<number | undefined>(undefined);
  /**
   * Asks the composer for the focus, the caret at `at` (unset: where it was): an entry edited, a script opened, Clear,
   * Run pressed. The composer takes it (and sets it back) once it is in place.
   */
  readonly focus = new State<{ at?: number } | undefined>(undefined);
  readonly bangDialect: State<Dialect | undefined>;
  readonly inspection: ReadonlyState<Inspection>;
  readonly assist: ReadonlyState<Assist>;
  readonly #history: string[];
  #at: number;
  #saved = '';
  #next = 0;
  #open: (view: string) => void = () => {};

  constructor(options: ConsoleMockOptions = {}) {
    const { plugin, manager } = createMock();
    this.plugin = plugin;
    this.manager = manager;
    this.dialect = new State<Dialect>(options.dialect ?? 'pymol');
    this.draft = new State(options.draft ?? '');
    this.entries = new State<readonly ConsoleEntry[]>((options.entries ?? []).map((e) => ({ ...e, id: this.#next++ })));
    this.card = new State<'off' | 'typed' | 'asked'>(options.card ?? 'typed');
    this.active = new State(options.active ?? -1);
    this.bangDialect = new State(options.bangDialect);
    this.#history = [...(options.history ?? [])];
    this.#at = this.#history.length;
    this.inspection = derive([this.draft, this.dialect], (t, d) => inspect(t, d));
    this.assist = derive([this.draft, this.dialect, this.card], (t, d, c) =>
      c === 'off' ? { items: [], typed: '' } : assist(t, d, c === 'asked'),
    );
    this.#register();
  }

  /** The shell's opener (the Console tab), given by the shell once made. */
  connect(open: (view: string) => void) {
    this.#open = open;
  }

  dispose() {
    this.status.retire();
  }

  setDraft(text: string) {
    this.draft.set(text);
    this.#at = this.#history.length;
    // A keystroke brings the card back after Esc; a row picked is none again when the rows change.
    if (this.card.value === 'off') this.card.set('typed');
    this.active.set(-1);
  }

  focusComposer(at?: number) {
    this.focus.set({ at });
  }

  /** ↑ at the input's first line: the line before in the history (the draft kept to come back to). */
  previous() {
    if (this.#at === 0) return;
    if (this.#at === this.#history.length) this.#saved = this.draft.value;
    this.#at--;
    this.draft.set(this.#history[this.#at]);
    // A line recalled comes without its card, so ↑/↓ go on through the history.
    this.card.set('off');
  }

  next() {
    if (this.#at >= this.#history.length) return;
    this.#at++;
    this.draft.set(this.#at === this.#history.length ? this.#saved : this.#history[this.#at]);
    this.card.set('off');
  }

  /** ↑/↓ in the card: the picked row, wrapping. */
  move(by: 1 | -1) {
    const n = this.assist.value.items.length;
    if (!n) return;
    const at = this.active.value;
    this.active.set(by > 0 ? (at + 1) % n : at <= 0 ? n - 1 : at - 1);
  }

  /** Tab or Enter on a row: the row's text in the input (a completion edits the line, never runs it). */
  accept(index = Math.max(0, this.active.value)) {
    const item = this.assist.value.items[index];
    if (!item) return;
    this.draft.set(item.text);
    this.card.set('typed');
    this.active.set(-1);
  }

  /** Runs the draft as `script.run` (one step); its entry goes to the transcript, its outcome to the status line. */
  submit(text = this.draft.value, file?: string) {
    if (!text.trim()) return;
    if (this.#history[this.#history.length - 1] !== text) this.#history.push(text);
    this.#at = this.#history.length;
    this.draft.set('');
    this.card.set('typed');
    this.active.set(-1);
    const prefixed = dialectPrefix(text);
    this.plugin.commands.run('script.run', {
      dialect: prefixed?.dialect ?? this.dialect.value,
      text,
      ...(file ? { file } : {}),
      origin: 'console',
    });
  }

  /** An entry's text back in the input, in its dialect, to change and run again. */
  edit(entry: ConsoleEntry) {
    this.dialect.set(entry.dialect);
    this.setDraft(entry.input);
    this.focusComposer(entry.input.length);
  }

  /** A script file opened (Import, a drop on the console or the viewer): into the composer; Enter runs it (EC-289). */
  openScript(name: string, text: string) {
    this.dialect.set(/\.(tcl|vmd)$/.test(name) ? 'vmd' : 'pymol');
    this.setDraft(text);
    this.card.set('off');
    this.focusComposer(text.length);
    this.plugin.commands.run('script.console', {});
    this.status.post(`Opened ${name} in the console`, 'info', { detail: 'Enter runs it' });
  }

  clear() {
    this.entries.set([]);
  }

  #push(e: Omit<ConsoleEntry, 'id'>): number {
    const id = this.#next++;
    this.entries.set([...this.entries.value, { ...e, id }]);
    return id;
  }

  #register() {
    const { plugin, status } = this;
    // script.run: one submission, one step, all or nothing (extensions.md, Command language; EC-228).
    plugin.register(
      'script.run',
      (a: { dialect: Dialect; text: string; file?: string; origin?: 'console' | 'menu' }) => {
        const outcome = run(a.text, a.dialect);
        const id = a.origin === 'console' ? this.#push({ ...outcome, ...(a.file ? { file: a.file } : {}) }) : undefined;
        const show = () => {
          this.#open('console');
          if (id !== undefined) this.reveal.set(id);
        };
        if (outcome.state === 'failed') {
          const first = outcome.lines[0];
          const actions = [
            ...(/No entry/.test(first.text)
              ? [{ label: 'Retry', run: () => plugin.commands.run('script.run', a) }]
              : []),
            { label: 'Show', run: show },
          ];
          status.post(`${DialectNames[outcome.dialect]}: ${first.text}`, 'error', {
            detail: outcome.lines.length > 1 ? 'Nothing was applied.' : first.hint,
            actions,
          });
          return {
            ok: false,
            class: /No entry/.test(first.text) ? 'failed' : 'invalid',
            message: first.text,
            hint: first.hint,
            detail: { code: 'struct.ext.script.failed' },
          };
        }
        const said = outcome.lines.find((l) => l.kind === 'did' || l.kind === 'value');
        status.post(said?.text ?? 'Done', 'success', { detail: DialectNames[outcome.dialect] });
        for (const w of outcome.lines.filter((l) => l.kind === 'warning')) status.post(w.text, 'warning');
        return { ok: true, changed: true };
      },
    );
    plugin.register('script.console', () => {
      this.#open('console');
      return { ok: true, changed: false };
    });
  }

  /** The command menu's prefixes (F-EXT-CMDL-2): `pymol `, `vmd `, and `!` for the person's default dialect. */
  prefixes(close: () => void): CommandMenuPrefix[] {
    const rows = (prefix: string, dialect: Dialect, text: string): CommandMenuItem[] => {
      const name = DialectNames[dialect];
      if (!text.trim())
        return [
          {
            id: `${dialect}:help`,
            label: `Type a ${name} command`,
            detail:
              dialect === 'pymol'
                ? 'show sticks, resn REA · color red, chain A · help'
                : 'mol addrep top · mol color Chain · help',
            icon: 'terminal',
            run: () => true,
          },
        ];
      const i = inspect(text, dialect);
      const a = assist(text, dialect);
      const completions: CommandMenuItem[] = a.items.map((c) => ({
        id: `${dialect}:complete:${c.label}`,
        label: c.label,
        ...(c.detail ? { detail: c.detail } : {}),
        run: () => ({ text: `${prefix}${c.text}` }),
      }));
      if (i.kind === 'error') {
        const first: CommandMenuItem = {
          id: `${dialect}:error`,
          label: i.message,
          detail: i.hint ?? '',
          icon: 'circle-alert',
          // A line that does not read stays in the menu to be fixed.
          run: () => true,
        };
        return completions.length ? [...completions, first] : [first];
      }
      const runRow: CommandMenuItem = {
        id: `${dialect}:run`,
        label: i.kind === 'ready' ? i.does : 'Nothing to run',
        detail: i.kind === 'ready' && i.warnings.length ? i.warnings.join(' · ') : `${name} · Enter runs it`,
        icon: 'terminal',
        run: () => {
          this.plugin.commands.run('script.run', { dialect, text, origin: 'menu' });
          close();
        },
      };
      return [runRow, ...completions];
    };
    const word = (dialect: Dialect): CommandMenuPrefix => ({
      char: `${dialect} `,
      title: `${DialectNames[dialect]} command`,
      placeholder: `A ${DialectNames[dialect]} command`,
      items: (text) => rows(`${dialect} `, dialect, text),
    });
    const choose = (d: Dialect, label: string): CommandMenuItem => ({
      id: `command-language:dialect:${d}`,
      label,
      detail: 'Kept with your preferences',
      icon: 'terminal',
      run: () => {
        this.bangDialect.set(d);
        return { text: '!' };
      },
    });
    return [
      word('pymol'),
      word('vmd'),
      {
        char: '!',
        title: 'Command in your default dialect',
        placeholder: 'A command in your default dialect (PyMOL or VMD)',
        items: (text) => {
          const d = this.bangDialect.value;
          if (!d) return Dialects.map((x) => choose(x, `Read ! as ${DialectNames[x]}`));
          const r = rows('!', d, text);
          if (text.trim()) return r;
          const other = Dialects.find((x) => x !== d)!;
          return [...r, choose(other, `Read ! as ${DialectNames[other]} instead of ${DialectNames[d]}`)];
        },
      },
    ];
  }
}
