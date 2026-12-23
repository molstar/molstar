/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type ReadonlyState, State } from '@molstar/core/reactive';
import type { StructExtensionCommands, StructResult } from '@molstar/struct-plugin';
import type { StructSceneModel } from '@molstar/struct-plugin/models/scene';
import { applyCompletion, type CompletionItem, complete, type Signature } from '../language/completion.js';
import { describeCommand } from '../language/describe.js';
import { formatDiagnostic } from '../language/diagnostics.js';
import { createScriptSession, type ScriptEnv, type ScriptSession } from '../language/env.js';
import { type Dialect, DialectNames } from '../language/ir.js';
import {
  type CompiledScript,
  compileScript,
  dialectOfFile,
  dialectPrefix,
  rootScripts,
  type ScriptOutput,
} from '../language/script.js';
import { envOf, type NamesModel } from './names.js';
import type { ScriptFile } from './stub.js';

// The console's model (_spec §11.2), DOM-free: the dialect, the draft and the files given with it (chips), the
// submissions with what each printed and said, the person's history of lines, the default dialect of the menu's `!`.
// A submission runs as `script.run` (one step) as the person's, or, `undo`/`redo` alone, as the plugin's history; a
// line that does not read stays in the composer and runs nothing. What it keeps lasts for the plugin's session.

const HistoryMax = 200;

/** The console's defaults (a host's `ConsoleModelOptions` override them). */
export const ConsoleDefaults = {
  /** 500 entries kept; past it the oldest go, and the transcript says how many went. */
  maxEntries: 500,
} as const;

export type ConsoleLineKind = 'did' | 'value' | 'warning' | 'note' | 'error';

export interface ConsoleLine {
  readonly kind: ConsoleLineKind;
  readonly text: string;
  /** What to do instead (an error's). */
  readonly hint?: string;
}

/** What a run came to: running, then done or failed with what it said. */
export interface ConsoleEntryResult {
  readonly state: 'running' | 'done' | 'failed';
  readonly lines: readonly ConsoleLine[];
  /** How long it ran (ms), once done. */
  readonly ms?: number;
}

export interface ConsoleEntry extends ConsoleEntryResult {
  readonly id: number;
  readonly dialect: Dialect;
  /** What ran: the text, or the script's name. */
  readonly input: string;
  /** It ran a script file, not a typed line (not editable). */
  readonly file?: true;
  /** Its result as it changes (`state`, `lines`, `ms` read it now): a run's end sets it, not the transcript. */
  readonly result: ReadonlyState<ConsoleEntryResult>;
}

/** An entry: what ran, fixed; what it came to, its own state (so a run's end copies no transcript). */
class Entry implements ConsoleEntry {
  readonly #result: State<ConsoleEntryResult>;
  readonly started: number;
  constructor(
    readonly id: number,
    readonly dialect: Dialect,
    readonly input: string,
    file: boolean,
    started: number,
  ) {
    if (file) (this as { file?: true }).file = true;
    this.started = started;
    this.#result = new State<ConsoleEntryResult>({ state: 'running', lines: [] });
  }
  get result(): ReadonlyState<ConsoleEntryResult> {
    return this.#result;
  }
  get state() {
    return this.#result.value.state;
  }
  get lines() {
    return this.#result.value.lines;
  }
  get ms() {
    return this.#result.value.ms;
  }
  finish(result: ConsoleEntryResult): this {
    this.#result.set(result);
    return this;
  }
}

/** What Enter will do, read as the draft is typed (the composer's live line). */
export type ConsoleInspection =
  | { readonly kind: 'empty' }
  | { readonly kind: 'ready'; readonly dialect: Dialect; readonly does: string; readonly warnings: readonly string[] }
  | { readonly kind: 'error'; readonly dialect: Dialect; readonly message: string; readonly hint?: string };

/** A completion of the draft: its word, and the draft with it. */
export interface ConsoleCompletion {
  readonly label: string;
  readonly detail?: string;
  readonly kind: CompletionItem['kind'];
  /** A color's RGB, for its swatch. */
  readonly rgb?: number;
  /** The draft with it. */
  readonly text: string;
}

/** What helps the person type: the completions of the word at the draft's end, and the command it is in. */
export interface ConsoleAssist {
  readonly items: readonly ConsoleCompletion[];
  /** The part of the word typed so far. */
  readonly typed: string;
  readonly signature?: Signature;
}

/** Lines that show what each dialect reads (the empty console's examples). */
export const ConsoleExamples: Readonly<Record<Dialect, readonly string[]>> = {
  pymol: ['fetch 1cbs', 'as cartoon', 'show sticks, resn REA', 'color red, chain A', 'zoom resn REA, 5', 'help'],
  vmd: [
    'mol pdbload 1cbs',
    'mol delrep 0 top',
    'mol representation NewCartoon',
    'mol addrep top',
    'set sel [atomselect top "resname REA"]',
    'help',
  ],
};

/** The script files the console runs, by extension; the other files are what they load. */
export const ScriptExtensions = ['pml', 'tcl', 'vmd'];

const decoder = new TextDecoder();

/** The texts of the scripts among files (by extension), by name. */
export function scriptTexts(files: readonly ScriptFile[]): Map<string, string> {
  const out = new Map<string, string>();
  for (const f of files) if (dialectOfFile(f.name)) out.set(f.name, decoder.decode(f.bytes));
  return out;
}

export interface ConsoleModelOptions {
  readonly commands: StructExtensionCommands;
  readonly scene: StructSceneModel;
  readonly names: NamesModel;
  /** Tcl variables and atomselect handles, across submissions (not undone, not saved, as in VMD). */
  readonly session: ScriptSession;
  /** The clock a run's time is read from (ms). */
  readonly now?: () => number;
  /** The entries kept (`ConsoleDefaults.maxEntries`); past it the oldest go. */
  readonly maxEntries?: number;
  /**
   * The plugin's one log (reporting › One log): a submission refused before it runs (a line that does not read, a file
   * not given) is written there, as a failed run is by the runner; the console's quiet runs say nothing else.
   */
  readonly log?: { write(entry: { text: string; kind: 'error'; source: string; code?: string }): unknown };
}

export class ConsoleModel {
  readonly #dialect = new State<Dialect>('pymol');
  readonly #entries = new State<readonly ConsoleEntry[]>([]);
  readonly #dropped = new State(0);
  readonly #draft = new State('');
  readonly #files = new State<readonly ScriptFile[]>([]);
  readonly #default = new State<Dialect | undefined>(undefined);
  readonly #history: string[] = [];
  /** Where ↑/↓ are in the history; `history.length`: the draft. */
  #at = 0;
  #saved = '';
  #next = 0;
  /** The runs, one after another: a submission made while one runs reads the scene that one leaves. */
  #queue: Promise<unknown> = Promise.resolve();
  readonly #now: () => number;

  constructor(readonly options: ConsoleModelOptions) {
    this.#now = options.now ?? (() => Date.now());
  }

  get dialect(): ReadonlyState<Dialect> {
    return this.#dialect;
  }
  get entries(): ReadonlyState<readonly ConsoleEntry[]> {
    return this.#entries;
  }
  /** How many of the oldest entries went past `maxEntries` (since the last Clear). */
  get dropped(): ReadonlyState<number> {
    return this.#dropped;
  }
  get draft(): ReadonlyState<string> {
    return this.#draft;
  }
  /** The files given with the draft (the composer's chips), until Enter. */
  get files(): ReadonlyState<readonly ScriptFile[]> {
    return this.#files;
  }
  /** The menu's `!` dialect: none until chosen. */
  get defaultDialect(): ReadonlyState<Dialect | undefined> {
    return this.#default;
  }
  get history(): readonly string[] {
    return this.#history;
  }

  /** The console's dialect; the menu's `!` follows it once chosen there or here. */
  setDialect(d: Dialect): void {
    this.#dialect.set(d);
  }

  setDefaultDialect(d: Dialect): void {
    this.#default.set(d);
    this.#dialect.set(d);
  }

  setDraft(text: string): void {
    this.#draft.set(text);
    this.#at = this.#history.length;
  }

  /** Files given with the draft (a drop, Import, a script opened from Open files): chips until Enter. */
  addFiles(files: readonly ScriptFile[]): void {
    const names = new Set(files.map((f) => f.name));
    this.#files.set([...this.#files.value.filter((f) => !names.has(f.name)), ...files]);
    const script = files.find((f) => dialectOfFile(f.name));
    if (script) this.#dialect.set(dialectOfFile(script.name)!);
  }

  removeFile(name: string): void {
    this.#files.set(this.#files.value.filter((f) => f.name !== name));
  }

  /** The line before in the history (↑); the draft is kept to come back to. */
  previous(): void {
    if (this.#at === 0) return;
    if (this.#at === this.#history.length) this.#saved = this.#draft.value;
    this.#at--;
    this.#draft.set(this.#history[this.#at]);
  }

  /** The line after (↓), back to the draft at the end. */
  next(): void {
    if (this.#at >= this.#history.length) return;
    this.#at++;
    this.#draft.set(this.#at === this.#history.length ? this.#saved : this.#history[this.#at]);
  }

  clear(): void {
    this.#entries.set([]);
    this.#dropped.set(0);
  }

  /** What names mean now: for the preview and completion (no run). */
  env(files: readonly string[] = []): ScriptEnv {
    return envOf(this.options.scene, this.options.names.value, files);
  }

  /** A submission compiled against the scene now, without running it. */
  preview(text: string, dialect: Dialect, files: readonly ScriptFile[] = []): CompiledScript {
    const env = { ...this.env(files.map((f) => f.name)), scripts: scriptTexts(files) };
    return compileScript(text, dialect, env, this.options.session);
  }

  /** Why Run is greyed, or undefined when Enter runs. */
  runRefusal(): string | undefined {
    if (!this.#draft.value.trim() && !this.#files.value.length) return 'Type a command first';
    const i = this.inspect(this.#draft.value);
    if (i.kind === 'error') return `It does not read: ${i.message}`;
    return undefined;
  }

  /** Why Clear is greyed, or undefined. */
  clearRefusal(): string | undefined {
    return this.#entries.value.length ? undefined : 'Nothing to clear';
  }

  /**
   * Enter: the chips' scripts, then the draft, each a submission. A typed line that does not read stays in the composer
   * and runs nothing (its error is the live line); a `pymol ` or `vmd ` first word runs it in that dialect.
   */
  async submit(text = this.#draft.value): Promise<readonly ConsoleEntry[]> {
    const files = this.#files.value;
    if (!text.trim() && !files.length) return [];
    if (text.trim() && this.inspect(text).kind === 'error') return [];
    if (text.trim()) this.#remember(text);
    this.#draft.set('');
    this.#files.set([]);
    this.#at = this.#history.length;
    const runs: Promise<ConsoleEntry>[] = [];
    if (files.length) runs.push(...this.#openFiles(files, !text.trim()));
    if (text.trim()) {
      const prefixed = dialectPrefix(text);
      const dialect = prefixed?.dialect ?? this.#dialect.value;
      runs.push(this.#enqueue(() => this.#run(dialect, prefixed ? prefixed.rest : text, text, files)));
    }
    return Promise.all(runs);
  }

  /**
   * The chips' scripts, each no other one includes, in the dialect its extension says (the others run where they are
   * included); files without a script, `alone`, are loaded as the lines that load them (`load 1cbs.cif`).
   */
  #openFiles(files: readonly ScriptFile[], alone: boolean): Promise<ConsoleEntry>[] {
    const texts = scriptTexts(files);
    const roots = new Set(rootScripts(texts));
    // Scripts that all include each other have no root: each runs (and says it includes itself).
    const scripts = files.filter((f) => (roots.size ? roots.has(f.name) : texts.has(f.name)));
    if (!scripts.length) {
      if (!alone) return [];
      const dialect = this.#dialect.value;
      const quoted = (name: string) => (/[\s,;"'{}]/.test(name) ? `"${name.replace(/"/g, '')}"` : name);
      const text = files
        .map((f) => (dialect === 'pymol' ? `load ${quoted(f.name)}` : `mol new ${quoted(f.name)}`))
        .join('\n');
      return [this.#enqueue(() => this.#run(dialect, text, text, files))];
    }
    return scripts.map((script) =>
      this.#enqueue(() =>
        this.#run(dialectOfFile(script.name)!, texts.get(script.name) ?? '', script.name, files, true),
      ),
    );
  }

  /** Runs after what was submitted before; the entry shows at once, as running. */
  #enqueue<T>(work: () => Promise<T>): Promise<T> {
    const next = this.#queue.then(work, work);
    this.#queue = next.catch(() => undefined);
    return next;
  }

  async #run(
    dialect: Dialect,
    text: string,
    input: string,
    files: readonly ScriptFile[],
    file = false,
  ): Promise<ConsoleEntry> {
    const entry = this.#push(dialect, input, file);
    // Everything that does not read, at once, before anything runs (the run would say only the first).
    const preview = this.preview(text, dialect, files);
    const errors = preview.diagnostics.filter((d) => d.severity === 'error');
    if (errors.length) {
      const lines = errors.map((d) => ({
        kind: 'error' as const,
        text: formatDiagnostic(text, { ...d, hint: undefined } as typeof d),
        ...(d.hint ? { hint: d.hint } : {}),
      }));
      this.#logRefusal(lines.map((l) => l.text).join('\n'), 'command-language.invalid');
      return this.#finish(entry, 'failed', lines);
    }
    const lone = preview.commands.length === 1 ? preview.commands[0] : undefined;
    const commands = this.options.commands;
    if (lone?.kind === 'history') {
      // quiet, as every run of the console: its entry says what came of it
      const r = await commands.run(`history.${lone.action}`, {}, { origin: 'person', quiet: true });
      if (!r.ok && r.code === 'blocked') this.#logRefusal(r.message, r.detail?.code);
      return this.#finish(entry, r.ok ? 'done' : 'failed', [
        { kind: r.ok ? 'did' : 'error', text: r.ok ? r.message || `Did ${lone.action}.` : r.message },
      ]);
    }
    const r: StructResult = await commands.run(
      'script.run',
      { dialect, source: text, files: [...files] },
      { origin: 'person', quiet: true },
    );
    const value = (r.ok ? r.value : (r.detail as { data?: unknown } | undefined)?.data) as
      | { outputs?: readonly ScriptOutput[] }
      | undefined;
    const lines: ConsoleLine[] = (value?.outputs ?? []).map((o) => ({ kind: o.kind, text: o.text }));
    if (!r.ok) {
      // a refusal (`check`) is no run the runner logs; a failed run it logged already
      if (r.code === 'invalid' || r.code === 'blocked')
        this.#logRefusal(r.message, (r.detail as { code?: string } | undefined)?.code);
      return this.#finish(entry, 'failed', [
        ...lines,
        { kind: 'error', text: r.message, ...(r.hint ? { hint: r.hint } : {}) },
      ]);
    }
    return this.#finish(entry, 'done', lines.length ? lines : [{ kind: 'did', text: r.message || 'Done.' }]);
  }

  /** A refused submission in the plugin's log, as the runner writes a failed run (source `script`). */
  #logRefusal(text: string, code?: string) {
    this.options.log?.write({ text, kind: 'error', source: 'script', ...(code ? { code } : {}) });
  }

  /** A new entry, running, at the end; past `maxEntries` the oldest go (the copy is at most that long). */
  #push(dialect: Dialect, input: string, file: boolean): Entry {
    const entry = new Entry(this.#next++, dialect, input, file, this.#now());
    const list = this.#entries.value;
    const max = Math.max(1, this.options.maxEntries ?? ConsoleDefaults.maxEntries);
    const over = list.length + 1 - max;
    if (over > 0) {
      this.#entries.set([...list.slice(over), entry]);
      this.#dropped.set(this.#dropped.value + over);
    } else this.#entries.set([...list, entry]);
    return entry;
  }

  /** Its result, set on the entry alone. */
  #finish(entry: Entry, state: ConsoleEntry['state'], lines: readonly ConsoleLine[]): ConsoleEntry {
    return entry.finish({ state, lines, ms: Math.max(0, Math.round(this.#now() - entry.started)) });
  }

  /** What Enter will do with a line (the chips' scripts first), or why it will not; nothing runs. */
  inspect(text: string): ConsoleInspection {
    const files = this.#files.value;
    if (!text.trim()) {
      if (!files.length) return { kind: 'empty' };
      const scripts = rootScripts(scriptTexts(files));
      const names = scripts.length ? scripts : files.map((f) => f.name);
      const dialect = scripts.length ? dialectOfFile(scripts[0])! : this.#dialect.value;
      for (const name of scripts) {
        const compiled = this.preview(scriptTexts(files).get(name) ?? '', dialectOfFile(name)!, files);
        const error = compiled.diagnostics.find((d) => d.severity === 'error');
        if (error)
          return {
            kind: 'error',
            dialect,
            message: `${name}: ${error.message}`,
            ...(error.hint ? { hint: error.hint } : {}),
          };
      }
      return { kind: 'ready', dialect, does: `run ${names.join(', ')}`, warnings: [] };
    }
    const prefixed = dialectPrefix(text);
    const dialect = prefixed?.dialect ?? this.#dialect.value;
    const body = prefixed ? prefixed.rest : text;
    if (!body.trim()) return { kind: 'empty' };
    const compiled = this.preview(body, dialect, files);
    const error = compiled.diagnostics.find((d) => d.severity === 'error');
    if (error) {
      return {
        kind: 'error',
        dialect,
        message: formatDiagnostic(body, { ...error, hint: undefined } as typeof error),
        ...(error.hint ? { hint: error.hint } : {}),
      };
    }
    const does = compiled.commands.map(describeCommand).filter(Boolean);
    return {
      kind: 'ready',
      dialect,
      does: does.length > 3 ? `${does.slice(0, 3).join('; ')}; and ${does.length - 3} more` : does.join('; '),
      warnings: compiled.diagnostics.filter((d) => d.severity !== 'error').map((d) => d.message),
    };
  }

  /**
   * The completions of the word at the draft's end (at most `max`), and the command it is in. An empty draft has none
   * unless `asked` (Mod+I: every command).
   */
  assist(text: string, max = 12, asked = false): ConsoleAssist {
    if (!text.trim() && !asked) return { items: [], typed: '' };
    const prefixed = dialectPrefix(text);
    const dialect = prefixed?.dialect ?? this.#dialect.value;
    const head = prefixed ? text.slice(0, prefixed.offset) : '';
    const body = prefixed ? prefixed.rest : text;
    const c = complete(body, dialect, this.env());
    const typed = body.slice(c.from, c.to);
    const items = c.items
      .filter((i) => i.label.toLowerCase() !== typed.toLowerCase())
      .slice(0, max)
      .map(
        (i): ConsoleCompletion => ({
          label: i.label,
          kind: i.kind,
          ...(i.detail ? { detail: i.detail } : {}),
          ...(i.rgb !== undefined ? { rgb: i.rgb } : {}),
          text: head + applyCompletion(body, c, i),
        }),
      );
    return { items, typed, ...(c.signature ? { signature: c.signature } : {}) };
  }

  /** The line with its first completion applied, or undefined when there is none (Tab with no card open). */
  completeLine(text: string): string | undefined {
    const first = this.assist(text, 1).items[0];
    return first?.text;
  }

  /** An entry's text back in the composer, to change and run again. */
  edit(entry: ConsoleEntry): void {
    if (entry.file) return;
    this.setDialect(entry.dialect);
    this.setDraft(entry.input);
  }

  #remember(text: string): void {
    if (this.#history[this.#history.length - 1] !== text) this.#history.push(text);
    if (this.#history.length > HistoryMax) this.#history.splice(0, this.#history.length - HistoryMax);
  }

  /** What the field says it reads, for its placeholder. */
  placeholder(d: Dialect): string {
    return d === 'pymol' ? 'A PyMOL command: show sticks, resn REA' : 'A VMD command: mol addrep top';
  }

  /** The dialect's name. */
  name(d: Dialect): string {
    return DialectNames[d];
  }
}

/** A fresh console session (Tcl variables and handles). */
export const newSession = createScriptSession;
