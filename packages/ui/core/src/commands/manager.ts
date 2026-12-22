/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The command manager (commands §4): what is registered, what matches, what is open, what runs and what came of it,
// the menu's highlighted row, and the keys. A host's `run` and the lane are §4.6–4.7 (`run-queue.ts`), a group
// `group.ts`.

import { type Observable, type ReadonlyState, ReactiveModel, State, Subject } from '@molstar/core/reactive';
import { argsFor } from '../forms/flat-fields.js';
import { type CommandBrowse, CommandBrowser } from './browse.js';
import { KeyContexts } from './contexts.js';
import { CommandInvocation } from './invocation.js';
import { errorMessage } from './invocation-model.js';
import { isMac, isPlainChord, type KeyChord, type KeyEventLike } from '../keys/keys.js';
import { KeyIndex, Keymap, type KeymapOptions } from './keymap.js';
import { type CommandMatch, type CommandQuery, isListed, queryCommands } from './query.js';
import { CommandRegistry, type LazyCommands, type LazyRegistration } from './registry.js';
import { checkFormat } from './format.js';
import { type GroupFrame, type GroupOptions, type GroupScope, openFrame, RunGroups } from './group.js';
import { type CommandRun, inLane, type RunEntry, RunQueue, waitTurn } from './run-queue.js';
import { Transactions } from './transactions.js';
import { checkArgs, mergeArgs, refusalOf } from './validate.js';
import type {
  CommandArgs,
  CommandAssistant,
  CommandDefinition,
  CommandFormats,
  CommandGroup,
  CommandGroupHooks,
  CommandOutcome,
  CommandPreset,
  CommandRefusal,
  CommandResult,
  CommandValues,
  PreviewSink,
  RecentsStore,
  CommandRunOptions,
  RunOutcome,
} from './types.js';

export type { CommandRun } from './run-queue.js';

export interface CommandManagerOptions<Ctx> {
  /** What commands see: the app, the selection, the focused view… */
  context: ReadonlyState<Ctx>;
  formats: CommandFormats<Ctx>;
  preview?: PreviewSink;
  assistant?: CommandAssistant<Ctx>;
  recents?: RecentsStore;
  /** How many recent commands are kept (default 5). */
  maxRecents?: number;
  /**
   * What in the context previews read: an open invocation's preview is drawn again when one of them changes
   * (`Object.is`, item by item). Without it, every change of the context draws it again.
   */
  previewDeps?: (ctx: Ctx) => readonly unknown[];
  /** The app's keys and the store of the person's remaps (commands §6.3). */
  keymap?: KeymapOptions;
  /** Ms a highlighted row stays before it is previewed and counted (`browse`, default 80). */
  browseDelay?: number;
  /** A group's checkpoint when its call gives none (commands §4.6, `group`): the host's history; read at each call. */
  groupHooks?: CommandGroupHooks;
  /**
   * A gesture's step ends (commands §4.6, `endGesture`): the host's history closes the step its runs with that gesture
   * joined; `discard`: they were put back (a cancelled drag), no step.
   */
  endGesture?(gesture: string, options: { readonly discard: boolean }): void;
}

export type OpenResult<Ctx> =
  | { kind: 'form'; invocation: CommandInvocation<Ctx> }
  | { kind: 'ran'; result: Promise<CommandResult | undefined> }
  | { kind: 'blocked'; reason: string };

/** Who a settled run reports to: its command and the registration it ran under. */
type Reporter<Ctx> = Pick<RunEntry<Ctx>, 'command' | 'owner'>;

const effectOf = <Ctx>(c: CommandDefinition<Ctx>) => c.effect ?? 'commit';
const titleOf = <Ctx>(c: CommandDefinition<Ctx>) => c.title.replace(/…$/, '');
type Failure = Extract<RunOutcome, { ok: false }>;
const aborted: Failure = { ok: false, code: 'aborted', message: 'Aborted.' };

/** A run's throw as a failure: its message, its `code` and `data`, and its `hint` and `field` when it carries them. */
function failure(e: unknown): Failure {
  const coded = e as { code?: unknown; data?: unknown; hint?: unknown; field?: unknown } | undefined;
  const detail =
    typeof coded?.code === 'string'
      ? { detail: { code: coded.code, ...(coded.data !== undefined ? { data: coded.data } : {}) } }
      : {};
  return {
    ok: false,
    code: 'failed',
    message: errorMessage(e),
    ...detail,
    ...(typeof coded?.hint === 'string' ? { hint: coded.hint } : {}),
    ...(typeof coded?.field === 'string' ? { field: coded.field } : {}),
  };
}

export class CommandManager<Ctx> extends ReactiveModel {
  readonly #options: CommandManagerOptions<Ctx>;
  readonly #registry: CommandRegistry<Ctx>;
  /** Which key runs which command: the commands' own, the app's, the person's (commands §6.3). */
  readonly keymap: Keymap;
  /** The key contexts the app enters and leaves (commands §6.2): a command's `context` works only while it is active. */
  readonly contexts: KeyContexts = new KeyContexts();
  readonly #keys: KeyIndex<Ctx>;
  readonly #active = new State<CommandInvocation<Ctx> | undefined>(undefined);
  readonly #queue = new RunQueue<Ctx>();
  readonly #groups = new RunGroups<Ctx>({
    queue: this.#queue,
    run: (id, args, options, frame) => this.#run(id, args, options, frame),
    report: (outcome) => this.#outcomes.next(outcome),
    failure,
  });
  readonly #recents: State<readonly string[]>;
  readonly #outcomes = new Subject<CommandOutcome<Ctx>>();
  /** The groups' shared values the person picked, by group id. */
  readonly #shared = new State<Readonly<Record<string, string>>>({});
  readonly #browser: CommandBrowser<Ctx>;
  readonly #blocked = (c: CommandDefinition<Ctx>) => this.blocked(c);
  /** The key runs in flight of commands that `repeats`, by id: what a repeated keydown waits for (commands §6.1). */
  readonly #held = new Map<string, Promise<unknown>>();
  /** For a repeat: a command whose own run is in flight keeps its key, whatever its `when` says during the run. */
  readonly #blockedHeld = (c: CommandDefinition<Ctx>) => (this.#held.has(c.id) ? undefined : this.blocked(c));
  /** The last press a command that `repeats` took: its key and the command, whose alone the key's repeats are. */
  #pressedKey: string | undefined;
  #pressedId: string | undefined;
  /** The optimistic transactions (commands §4.8): keyed edits, the latest sent, one step each. */
  readonly transactions: Transactions = new Transactions({ endGesture: (g, o) => this.endGesture(g, o) });

  constructor(options: CommandManagerOptions<Ctx>) {
    super();
    this.#options = options;
    this.keymap = new Keymap(options.keymap);
    this.#keys = new KeyIndex(this.keymap);
    this.#registry = new CommandRegistry<Ctx>((gone) => this.#removed(gone));
    this.#browser = new CommandBrowser<Ctx>({
      context: options.context,
      preview: options.preview,
      delay: options.browseDelay ?? 80,
      blocked: this.#blocked,
      args: (c, ctx) => this.#argsFor(c, ctx),
    });
    let saved: string[] = [];
    try {
      saved = options.recents?.load() ?? [];
    } catch {
      saved = [];
    }
    this.#recents = new State<readonly string[]>(saved);
  }

  get context(): ReadonlyState<Ctx> {
    return this.#options.context;
  }
  get commands(): ReadonlyState<readonly CommandDefinition<Ctx>[]> {
    return this.#registry.commands;
  }
  get groups(): ReadonlyState<readonly CommandGroup[]> {
    return this.#registry.groups;
  }
  /** The open invocation, if any. */
  get active(): ReadonlyState<CommandInvocation<Ctx> | undefined> {
    return this.#active.asReadonly;
  }
  get recents(): ReadonlyState<readonly string[]> {
    return this.#recents.asReadonly;
  }
  /**
   * The run holding the lane (a `commit`, `output` or `history` run, commands §4.7), if any: no other lane command opens
   * until it settles.
   */
  get running(): ReadonlyState<CommandRun<Ctx> | undefined> {
    return this.#queue.running;
  }
  /** Every run in flight, in the order they started: the lane's (running or queued) and those beside it. */
  get runs(): ReadonlyState<readonly CommandRun<Ctx>[]> {
    return this.#queue.runs;
  }
  /** What came of each run, once, as it settles; never replayed to a later subscriber. */
  get outcomes(): Observable<CommandOutcome<Ctx>> {
    return this.#outcomes.asObservable();
  }

  // --- Registration (commands §4.1–4.2) ----------------------------------------------------------------

  /**
   * Adds commands (a screen's, while it is mounted) as one change; the returned function takes them away, cancelling a
   * run of theirs and closing their invocation. A run that settles after that reports to no one. An id already
   * registered (or repeated in `defs`) throws, naming it, and nothing is added.
   */
  register(defs: readonly CommandDefinition<Ctx>[]): () => void {
    return this.#registry.register(defs);
  }

  /** Adds groups to the command tree; the returned function takes them away. A taken id throws, adding nothing. */
  registerGroups(groups: readonly CommandGroup[]): () => void {
    return this.#registry.registerGroups(groups);
  }

  /** Adds commands made when wanted (commands §4.2). */
  registerLazy(source: LazyCommands<Ctx>): LazyRegistration {
    return this.#registry.registerLazy(source);
  }

  /** The lists are wanted (the menu, while open) until the returned release: lazy commands are made in a microtask. */
  want(): () => void {
    return this.#registry.want();
  }

  get(id: string): CommandDefinition<Ctx> | undefined {
    return this.#registry.get(id);
  }

  /**
   * The command registered under `id` now, without making lazy ones (commands §4.2): for a derived value or a render,
   * which must not register. A view that shows lazy commands holds `want()`, so they are made in a microtask.
   */
  registered(id: string): CommandDefinition<Ctx> | undefined {
    return this.#registry.byId().get(id);
  }

  /** A group's path from the top level to it (itself last); empty for none or an unknown id. */
  groupPath(id: string | undefined): CommandGroup[] {
    return this.#registry.groupPath(id);
  }

  /**
   * What a group holds (or the top level, for none): its subgroups and the commands it lists, in order; a subgroup
   * whose commands, at any depth, are all unlisted is left out (commands §4.3).
   */
  children(id: string | undefined): { groups: CommandGroup[]; commands: CommandMatch<Ctx>[] } {
    const { groups, commands } = this.#registry.children(id);
    return {
      groups: groups.length ? this.#listing(groups) : groups,
      commands: commands.filter(isListed).map((c) => this.#match(c)),
    };
  }

  /** The groups but those that hold commands and list none of them, at any depth. */
  #listing(groups: CommandGroup[]): CommandGroup[] {
    const all = this.#registry.commands.value;
    const unlisted = all.filter((c) => !isListed(c));
    if (unlisted.length === 0) return groups;
    const idsOf = (commands: readonly CommandDefinition<Ctx>[]) =>
      new Set(commands.flatMap((c) => this.groupPath(c.group).map((g) => g.id)));
    const hold = idsOf(unlisted);
    const list = idsOf(all.filter(isListed));
    return groups.filter((g) => !hold.has(g.id) || list.has(g.id));
  }

  /** Is the command inside the group (at any depth)? */
  inGroup(command: CommandDefinition<Ctx>, id: string): boolean {
    return this.groupPath(command.group).some((g) => g.id === id);
  }

  /** Why the command cannot run now (its `when`'s message, or the error it threw), if it cannot. */
  blocked(command: CommandDefinition<Ctx>): string | undefined {
    // `#refusal`'s message without its object: every keydown on a bound key asks (commands §6.1, allocates nothing)
    try {
      const answer = command.when?.(this.#options.context.value);
      return answer === true || !answer ? undefined : typeof answer === 'string' ? answer : answer.message;
    } catch (e) {
      return errorMessage(e);
    }
  }

  /** Its `when`'s refusal with its `detail` (commands §4.6), or the error it threw. */
  #refusal(command: CommandDefinition<Ctx>): ReturnType<typeof refusalOf> {
    try {
      return refusalOf(command.when?.(this.#options.context.value));
    } catch (e) {
      return { message: errorMessage(e) };
    }
  }

  /** The command's key now, after the app's and the person's keymap (commands §6.3). */
  shortcut(command: CommandDefinition<Ctx>): KeyChord | undefined {
    return this.keymap.shortcut(command);
  }

  /** Every key the command has now, its first the one `shortcut` gives (commands §6.3). */
  shortcuts(command: CommandDefinition<Ctx>): readonly KeyChord[] {
    return this.keymap.shortcuts(command);
  }

  // --- Shared arguments (commands §2.3) --------------------------------------------------------------

  /** The groups' shared values the person picked, by group id (the defaults are the groups'). */
  get shared(): ReadonlyState<Readonly<Record<string, string>>> {
    return this.#shared.asReadonly;
  }

  /** A group's shared value now: the person's pick, else its default; none for a group without one. */
  sharedValue(groupId: string): string | undefined {
    const g = this.#registry.groupsById().get(groupId);
    if (!g?.shared) return undefined;
    const v = this.#shared.value[groupId];
    return v !== undefined && g.shared.options.some(([o]) => o === v) ? v : g.shared.default;
  }

  /** Sets a group's shared value, for every command in it from now on. */
  setShared(groupId: string, value: string): void {
    if (this.#shared.value[groupId] !== value) this.#shared.set({ ...this.#shared.value, [groupId]: value });
  }

  /** The shared values a command gets from the groups it is in (the nearest group's wins for a name). */
  #sharedFor(command: CommandDefinition<Ctx>): Record<string, string> {
    const out: Record<string, string> = {};
    for (const g of this.groupPath(command.group)) {
      const v = g.shared ? this.sharedValue(g.id) : undefined;
      if (g.shared && v !== undefined) out[g.shared.name] = v;
    }
    return out;
  }

  /** What a command without params runs with: its defaults and its groups' shared values. */
  #argsFor(command: CommandDefinition<Ctx>, ctx: Ctx, given?: object): Record<string, unknown> {
    return { ...(command.defaults?.(ctx) ?? {}), ...this.#sharedFor(command), ...given };
  }

  // --- Finding (commands §4.3) ----------------------------------------------------------------------

  /** What the typed text matches: recent commands (nothing typed), matches with presets, a direct alias. */
  query(text: string): CommandQuery<Ctx> {
    this.#registry.fresh();
    return queryCommands(this.#registry.commands.value, text, {
      recents: this.#recents.value,
      byId: this.#registry.byId(),
      match: (c, preset) => this.#match(c, preset),
      presets: (c) => this.#presets(c),
      priority: (c) => this.priority(c),
    });
  }

  /** The command's priority now (commands §4.3), read from the context; 0 for none, a non-number or a throw. */
  priority(command: CommandDefinition<Ctx>): number {
    if (!command.priority) return 0;
    try {
      const v = command.priority(this.#options.context.value);
      return typeof v === 'number' && Number.isFinite(v) ? v : 0;
    } catch {
      return 0;
    }
  }

  #match(command: CommandDefinition<Ctx>, preset?: CommandPreset): CommandMatch<Ctx> {
    const blocked = this.blocked(command);
    return { command, ...(blocked ? { blocked } : {}), ...(preset ? { preset } : {}) };
  }

  /** A command's `listValues` rows, read once per context (the options of its select). */
  readonly #valueRows = new WeakMap<CommandDefinition<Ctx>, { ctx: Ctx; rows: readonly CommandPreset[] }>();

  #presets(command: CommandDefinition<Ctx>): readonly CommandPreset[] {
    try {
      const ctx = this.#options.context.value;
      const own = command.presets?.(ctx) ?? [];
      const name = command.listValues;
      if (name === undefined) return own;
      let read = this.#valueRows.get(command);
      if (!read || read.ctx !== ctx) {
        const param = command.params?.(ctx, {})[name];
        read = {
          ctx,
          // a value as a row (commands §5.6): a preset that sets that param, its id one no own preset has
          rows:
            param?.type === 'select'
              ? param.options.map(([value, label]) => ({
                  id: `\0${name}=${value}`,
                  title: `· ${label}`,
                  values: { [name]: value },
                  joined: true,
                }))
              : [],
        };
        this.#valueRows.set(command, read);
      }
      // none for a value an own preset already sets
      const covered = new Set(own.map((p) => p.values[name]));
      return read.rows.length ? [...own, ...read.rows.filter((r) => !covered.has(r.values[name]))] : own;
    } catch {
      return [];
    }
  }

  // --- Browsing (commands §4.5) ---------------------------------------------------------------------

  /** The menu's highlighted command (`browse`), and its count once there is one. */
  get browsing(): ReadonlyState<CommandBrowse | undefined> {
    return this.#browser.browsing;
  }

  /**
   * The menu's highlighted row (commands §4.5): a command without params that can run is previewed and counted after
   * `browseDelay`, for that row only; a move of the highlight (or none) aborts that and clears the preview.
   */
  browse(id: string | undefined): void {
    this.#browser.browse(id === undefined ? undefined : this.get(id));
  }

  // --- Opening and running (commands §4.4) ------------------------------------------------------------

  /**
   * Opens a command: its invocation (with a preset's values when one is named, or the values given: a row it is for),
   * or runs it at once, with those values, when it has no params. Refused while the open invocation runs, for a lane command while the lane
   * is busy (commands §4.7), and when the command cannot run; never throws.
   */
  open(id: string, tail?: string, preset?: string | CommandValues): OpenResult<Ctx> {
    const command = this.get(id);
    if (!command) return { kind: 'blocked', reason: `No command "${id}".` };
    const values =
      preset === undefined
        ? undefined
        : typeof preset === 'string'
          ? this.#presets(command).find((p) => p.id === preset)?.values
          : preset;
    if (typeof preset === 'string' && !values)
      return { kind: 'blocked', reason: `${command.title} has no "${preset}".` };
    const busy = this.#entryOf(this.#active.value) ?? (inLane(effectOf(command)) ? this.#queue.laneHead : undefined);
    if (busy) return { kind: 'blocked', reason: `${titleOf(busy.command)} is still running.` };
    const blocked = this.blocked(command);
    if (blocked) return { kind: 'blocked', reason: blocked };
    this.#browser.end();
    this.close();
    if (!command.params) return { kind: 'ran', result: this.#runNow(command, values) };
    const options = this.#options;
    const start = this.#sharedStart(command, values);
    let invocation: CommandInvocation<Ctx>;
    try {
      invocation = new CommandInvocation<Ctx>({
        command,
        context: options.context,
        formats: options.formats,
        ...(options.preview ? { preview: options.preview } : {}),
        ...(options.assistant ? { assistant: options.assistant } : {}),
        ...(options.previewDeps ? { previewDeps: options.previewDeps } : {}),
        ...(tail ? { tail } : {}),
        ...(start ? { preset: start } : {}),
        onRun: (signal) => {
          // The menu's path follows the lane's rules too (§4.7): history refused while the lane is busy; a queued
          // run asks `when` again at its turn. A refusal fails the run and the form shows why.
          const refused = this.#laneRefusal(command, undefined);
          if (refused) return Promise.reject(new Error(refused));
          const entry = this.#queue.add({
            command,
            effect: effectOf(command),
            owner: this.#registry.ownerOf(command),
            invocation,
            signal,
            cancel: () => invocation.cancel(),
          });
          if (entry.status === 'running') return undefined;
          return waitTurn(entry.turn, signal).then((ok) => {
            if (!ok) throw new Error('Aborted.');
            const blocked = this.blocked(command);
            if (blocked) throw new Error(blocked);
          });
        },
        runOptions: { origin: 'person', onProgress: (p) => this.#progress(this.#entryOf(invocation), p) },
        onSettled: (outcome) => this.#settled(invocation, outcome),
      });
    } catch (e) {
      return { kind: 'blocked', reason: errorMessage(e) };
    }
    this.#active.set(invocation);
    return { kind: 'form', invocation };
  }

  /** An invocation's start: the groups' shared values its params take, under the values it is opened with. */
  #sharedStart(command: CommandDefinition<Ctx>, values: CommandValues | undefined): CommandValues | undefined {
    const shared = this.#sharedFor(command);
    if (!Object.keys(shared).length) return values;
    let params: object;
    try {
      params = command.params?.(this.#options.context.value, values ?? {}) ?? {};
    } catch {
      return values;
    }
    const fit = Object.fromEntries(Object.entries(shared).filter(([k]) => k in params));
    return Object.keys(fit).length ? { ...fit, ...values } : values;
  }

  /** Closes the open invocation. False while it runs: cancel it instead. */
  close(): boolean {
    const active = this.#active.value;
    if (!active) return true;
    if (this.#entryOf(active)) return false;
    active.close();
    this.#active.set(undefined);
    return true;
  }

  /**
   * Cancels a run (an explicit act): the one with `id` (from `runs`), else the open invocation's, else the one holding
   * the lane. Its outcome follows when it settles.
   */
  cancel(id?: number): boolean {
    const entries = this.#queue.entries;
    const entry =
      id !== undefined ? entries.find((e) => e.id === id) : (this.#entryOf(this.#active.value) ?? this.#queue.laneHead);
    if (!entry) return false;
    this.#queue.cancelling(entry);
    entry.cancel();
    return true;
  }

  // --- A host's run (commands §4.6) --------------------------------------------------------------------

  /**
   * Runs a command with the given args, without an invocation: the args checked against its params (an unknown key or a
   * value out of range is `invalid`, naming what is allowed), then `when`, the formats and `check`, as the menu asks;
   * then the run, in the lane or beside it by its effect (§4.7). `dryRun` asks the command's `dryRun` instead, beside
   * every run, changing nothing. Aborting `signal` before the effect lands ends `aborted`. Never throws. `T` is what
   * `value` holds (the result's `data`, a dry run's value): untyped unless the caller names it, as a host layer that
   * types its commands does.
   */
  run<T = any>(id: string, args: object = {}, options: CommandRunOptions = {}): Promise<RunOutcome<T>> {
    return this.#run(id, args, options, this.#groups.frame(options.signal)) as Promise<RunOutcome<T>>;
  }

  /**
   * Runs several commands as one step, all or nothing (commands §4.6, `group`): the group takes the lane as one `commit`
   * run titled `label`; `fn`'s `run` passes it (its runs take the group's signal and `origin` unless they give their
   * own). `hooks` (else the manager's `groupHooks`): `begin` before `fn`, `commit` when it resolved and every inner run
   * succeeded, `rollback` otherwise; the first inner run that fails aborts the group's signal and is its result. One
   * outcome, none for its runs; `changed` when any inner run's was. Given a running lane run's signal (a group's, or a
   * command's composing others), it joins that run: no lane, no hooks, no outcome. Never throws.
   */
  group<R>(
    label: string,
    fn: (scope: GroupScope) => Promise<R>,
    hooks?: CommandGroupHooks,
    options: GroupOptions = {},
  ): Promise<RunOutcome<R>> {
    return this.#groups.group(label, fn, hooks ?? this.#options.groupHooks, options);
  }

  /**
   * Ends a gesture's step (commands §4.6): the runs made with `gesture` are one step, closed now rather than at the next
   * other run. `discard`: what they changed was put back (a cancelled drag): no step.
   */
  endGesture(gesture: string, options: { readonly discard?: boolean } = {}): void {
    this.#options.endGesture?.(gesture, { discard: options.discard === true });
  }

  /** A run, a group's when `frame` is given: its outcome is noted there, and it passes the group's lane. */
  #run(id: string, args: object, options: CommandRunOptions, frame: GroupFrame | undefined): Promise<RunOutcome> {
    const live = openFrame(frame);
    const run = this.#runOnce(id, args, options, live).then((outcome) => {
      // A dry run changes nothing: only its failure counts.
      if (live?.open && !(options.dryRun && outcome.ok)) live.note(outcome);
      return outcome;
    });
    // The group waits for it before it ends, awaited by `fn` or not.
    live?.track(run);
    return run;
  }

  async #runOnce(
    id: string,
    args: object,
    options: CommandRunOptions,
    frame: GroupFrame | undefined,
  ): Promise<RunOutcome> {
    const { signal, dryRun } = options;
    const command = this.get(id);
    if (!command) return { ok: false, code: 'not-found', message: `No command "${id}".` };
    if (signal?.aborted) return aborted;
    if (!dryRun && this.#cancelsFirst(command)) await this.transactions.cancelAll();
    if (!dryRun && this.#waitsForEdits(command)) await this.transactions.idle();
    const ctx = this.#options.context.value;
    const prepared = this.#prepare(command, args, ctx);
    if (!('args' in prepared)) return prepared;
    if (dryRun) {
      if (!command.dryRun) return { ok: false, code: 'invalid', message: `${titleOf(command)} has no dry run.` };
      try {
        const { dryRun: _, ...given } = options;
        const runSignal = signal ?? new AbortController().signal;
        const value = await command.dryRun(prepared.args, ctx, runSignal, { ...given, signal: runSignal });
        return signal?.aborted ? aborted : { ok: true, value, result: {} };
      } catch (e) {
        return signal?.aborted ? aborted : failure(e);
      }
    }
    const refused = this.#laneRefusal(command, signal, frame);
    if (refused) return { ok: false, code: 'blocked', message: refused };
    return this.#execute(command, prepared.args, options, false, frame);
  }

  /**
   * Why the lane refuses a run now (§4.7): a `history` run while the lane is busy (never queued, EC-130); a lane run
   * asked for from inside a running lane run that is not a group, or from inside any run of a group (it passes that
   * run's signal), which would wait for itself. A group's run (`frame`) passes the group's lane.
   */
  #laneRefusal(
    command: CommandDefinition<Ctx>,
    signal: AbortSignal | undefined,
    frame?: GroupFrame,
  ): string | undefined {
    const effect = effectOf(command);
    if (!inLane(effect)) return undefined;
    const head = this.#queue.laneHead;
    if (effect === 'history') return head ? `${titleOf(head.command)} is still running.` : undefined;
    if (frame) return undefined;
    const inside = signal ? this.#queue.entries.find((e) => e.signal === signal && e.status === 'running') : undefined;
    // A non-lane run outside a group: a lane run asked for from it queues (it never holds the lane).
    if (inside && (inLane(inside.effect) || openFrame(inside.within)))
      return `${titleOf(command)} cannot run inside ${titleOf(inside.command)}: a lane run never waits for another (commands §4.7).`;
    return undefined;
  }

  /**
   * Whether a host's `run` of the command would start now (commands §4.6): its `when`, and for a `history` command the
   * lane (§4.7); a lane command behind a busy lane is available (it queues). `undefined` for an unknown id.
   */
  describe(
    id: string,
  ): { available: true } | { available: false; reason: string; detail?: CommandRefusal } | undefined {
    const command = this.get(id);
    if (!command) return undefined;
    const blocked = this.#refusal(command);
    if (blocked) {
      const { message, detail } = blocked;
      return { available: false, reason: message, ...(detail ? { detail: { message, ...detail } } : {}) };
    }
    const refused = this.#laneRefusal(command, undefined);
    return refused ? { available: false, reason: refused } : { available: true };
  }

  /** A host's args checked and completed (defaults, shared values) the way the menu does, or why not. */
  #prepare(command: CommandDefinition<Ctx>, given: object, ctx: Ctx): { args: CommandArgs } | Failure {
    let args: Record<string, unknown>;
    try {
      const params = command.params?.(ctx, given as CommandValues);
      if (params) {
        const problem = checkArgs(params, given);
        if (problem) return { ok: false, code: 'invalid', ...problem };
        const shared = Object.entries(this.#sharedFor(command)).filter(([k]) => k in params);
        args = mergeArgs(params, { ...argsFor(params, {}), ...Object.fromEntries(shared) }, given);
      } else {
        args = this.#argsFor(command, ctx, given);
      }
    } catch (e) {
      return failure(e);
    }
    const blocked = this.#refusal(command);
    if (blocked) return { ok: false, code: 'blocked', ...blocked };
    for (const [field, hint] of Object.entries(command.fields ?? {})) {
      const format = hint.format ? this.#options.formats.get(hint.format) : undefined;
      const v = args[field];
      if (!format || typeof v !== 'string') continue;
      const r = checkFormat(format, v, ctx);
      if (!r.ok)
        return {
          ok: false,
          code: r.notFound ? 'not-found' : 'invalid',
          field,
          message: r.message,
          ...(r.hint ? { hint: r.hint } : {}),
          ...(r.code ? { detail: { code: r.code } } : {}),
        };
      // what the format made of it, as the menu's run gets (an item's name as its ref; commands §4.6)
      args[field] = r.value;
    }
    try {
      const problem = refusalOf(command.check?.(args, ctx));
      if (problem) return { ok: false, code: 'invalid', ...problem };
    } catch (e) {
      return { ok: false, code: 'invalid', message: errorMessage(e) };
    }
    return { args };
  }

  // --- Keys (commands §6.1) ---------------------------------------------------------------------------

  /**
   * Runs a command's key from a keydown the host forwards while the menu is closed; true when it took the event. A
   * refused command is a `blocked` outcome, except on a plain key, which is then not taken. Among the commands on its
   * key: element scopes, then the active contexts, then global (commands §6.2). A repeat is only a command's that
   * `repeats`, and that took the press.
   */
  handleKey(e: KeyEventLike, mac = isMac()): boolean {
    const key = e.code || e.key;
    // a new press of the key, whoever takes it: its repeats are no more the last one's
    if (!e.repeat && key === this.#pressedKey) this.#pressedKey = undefined;
    if (e.defaultPrevented || e.isComposing || e.key === 'Process') return false;
    const registry = this.#registry;
    // A key the app or the person bound may name a lazy command that is not made yet: made first. An unbound key
    // makes nothing (this runs at every keystroke).
    if (registry.anyStale && this.#keys.bound(registry.commands.value, e, mac)) registry.fresh();
    const blocked = e.repeat ? this.#blockedHeld : this.#blocked;
    const hit = this.#keys.find(registry.commands.value, e, mac, blocked, this.contexts.active.value);
    if (!hit) return false;
    const { command } = hit;
    const repeats = !!command.repeats && !command.params;
    // Held, it is its press's command only: with Ctrl released, a held Ctrl+Z repeats as z, another command's key.
    if (e.repeat && (!repeats || key !== this.#pressedKey || command.id !== this.#pressedId)) return false;
    // A repeat while the run before goes on is taken and dropped: a slow run never piles up behind a held key. Asked
    // before `when`, which may refuse because of that run: the key is the run's still, not the page's.
    if (e.repeat && this.#held.has(command.id)) return true;
    // A plain key (an arrow: the next page) is ambient: where its command cannot run, the key is not taken.
    if (isPlainChord(hit.chord) && this.blocked(command)) return false;
    if (!e.repeat && repeats) {
      this.#pressedKey = key;
      this.#pressedId = command.id;
    }
    const r = this.open(command.id);
    // A refusal is said at the press, not again at each repeat.
    if (r.kind === 'blocked' && !e.repeat) this.#outcomes.next({ kind: 'blocked', command, message: r.reason });
    if (r.kind === 'ran' && repeats) {
      this.#held.set(command.id, r.result);
      void r.result.finally(() => {
        if (this.#held.get(command.id) === r.result) this.#held.delete(command.id);
      });
    }
    return true;
  }

  // --- Internals -------------------------------------------------------------------------------------

  /** The run of an invocation, while it is in flight. */
  #entryOf(invocation: CommandInvocation<Ctx> | undefined): RunEntry<Ctx> | undefined {
    return invocation ? this.#queue.entries.find((e) => e.invocation === invocation) : undefined;
  }

  /** Commands going away: a run of theirs is cancelled (it reports to no one), their invocation closed. */
  #removed(gone: ReadonlySet<CommandDefinition<Ctx>>): void {
    for (const entry of this.#queue.entries) {
      if (!gone.has(entry.command)) continue;
      entry.cancel();
      this.#queue.remove(entry);
    }
    const active = this.#active.value;
    if (active && gone.has(active.command)) {
      active.close();
      this.#active.set(undefined);
    }
    const browsed = this.#browser.command;
    if (browsed && gone.has(browsed)) this.#browser.end();
  }

  /** A command without params, picked: its check, then its run in the lane or beside it; `values` over its defaults. */
  async #runNow(command: CommandDefinition<Ctx>, values?: CommandValues): Promise<CommandResult | undefined> {
    const ctx = this.#options.context.value;
    let args: CommandArgs = {};
    let problem: string | undefined;
    try {
      args = this.#argsFor(command, ctx, values);
      problem = refusalOf(command.check?.(args, ctx))?.message;
    } catch (e) {
      problem = errorMessage(e);
    }
    if (problem) {
      const owner = this.#registry.ownerOf(command);
      this.#report({ command, owner }, { kind: 'failed', command, message: problem }, true);
      return undefined;
    }
    if (this.#cancelsFirst(command)) await this.transactions.cancelAll();
    if (this.#waitsForEdits(command)) await this.transactions.idle();
    // the menu's, the palette's or a key's run: the person's (commands §4.6, `origin`)
    const r = await this.#execute(command, args, { origin: 'person' }, true);
    return r.ok ? r.result : undefined;
  }

  /**
   * One run through the queue (§4.7): it waits for its turn in the lane (a queued run aborted leaves it, `aborted`),
   * runs, reports its outcome and leaves. `remember`: a person's pick, kept in the recents.
   */
  async #execute(
    command: CommandDefinition<Ctx>,
    args: CommandArgs,
    options: CommandRunOptions,
    remember: boolean,
    frame?: GroupFrame,
  ): Promise<RunOutcome> {
    const { signal, dryRun: _, ...given } = options;
    const abort = new AbortController();
    const onAbort = () => abort.abort();
    signal?.addEventListener('abort', onAbort, { once: true });
    const entry = this.#queue.add({
      command,
      effect: effectOf(command),
      owner: this.#registry.ownerOf(command),
      signal: abort.signal,
      cancel: () => abort.abort(),
      ...(frame ? { within: frame } : {}),
    });
    // A group's runs report nothing: the group has one outcome (commands §4.6, `group`).
    const report = (outcome: CommandOutcome<Ctx>) => {
      if (!frame) this.#report(entry, outcome, remember);
    };
    try {
      if (entry.status === 'queued') {
        if (!(await waitTurn(entry.turn, abort.signal))) {
          this.#queue.remove(entry);
          report({ kind: 'cancelled', command });
          return aborted;
        }
        // The runs ahead changed the context: `when` is asked again at its turn.
        const blocked = this.#refusal(command);
        if (blocked) {
          this.#queue.remove(entry);
          report({ kind: 'blocked', command, message: blocked.message });
          return { ok: false, code: 'blocked', ...blocked };
        }
      }
      const onProgress = (p: { current: number; max: number; label?: string }) => {
        this.#progress(entry, p);
        given.onProgress?.(p);
      };
      const runOptions: CommandRunOptions = {
        ...given,
        signal: abort.signal,
        onProgress,
        ...(signal ? { callerSignal: signal } : {}),
      };
      const result = (await command.run(args, this.#options.context.value, abort.signal, runOptions)) ?? {};
      this.#queue.remove(entry);
      report({ kind: 'done', command, result });
      return {
        ok: true,
        result,
        ...(result.data !== undefined ? { value: result.data } : {}),
        ...(result.message !== undefined ? { message: result.message } : {}),
      };
    } catch (e) {
      this.#queue.remove(entry);
      if (abort.signal.aborted) {
        report({ kind: 'cancelled', command });
        return aborted;
      }
      const failed = failure(e);
      report({ kind: 'failed', command, message: failed.message });
      return failed;
    } finally {
      signal?.removeEventListener('abort', onAbort);
    }
  }

  /**
   * A `history` run (Undo) while a transaction is open cancels it first (commands §4.8): its optimistic value goes and
   * what it sent is put back with no step, then the run moves through the steps before.
   */
  /** A command that `awaitsEdits` (a save) while a transaction is open: it waits for it, before the lane. */
  #waitsForEdits(command: CommandDefinition<Ctx>): boolean {
    return !!command.awaitsEdits && this.transactions.pending.value > 0;
  }

  #cancelsFirst(command: CommandDefinition<Ctx>): boolean {
    return effectOf(command) === 'history' && this.transactions.pending.value > 0;
  }

  /** A run's progress, in `runs` (commands §4.6); a progress after it settled is dropped. */
  #progress(entry: RunEntry<Ctx> | undefined, p: { current: number; max: number; label?: string }): void {
    if (entry) this.#queue.progress(entry, { current: p.current, max: p.max, ...(p.label ? { label: p.label } : {}) });
  }

  /** An invocation settled: the run ends, its outcome is told, and it closes unless it stays to show an error. */
  #settled(invocation: CommandInvocation<Ctx>, outcome: CommandOutcome<Ctx>): void {
    const entry = this.#entryOf(invocation);
    if (entry) this.#queue.remove(entry);
    if (outcome.kind !== 'failed' && this.#active.value === invocation) {
      invocation.close();
      this.#active.set(undefined);
    }
    this.#report(entry ?? { command: outcome.command, owner: this.#registry.ownerOf(outcome.command) }, outcome, true);
  }

  #report(run: Reporter<Ctx>, outcome: CommandOutcome<Ctx>, remember: boolean): void {
    if (remember && outcome.kind === 'done') this.#remember(outcome.command);
    // Its registration went while it ran: there is no one to tell.
    if (!run.owner || this.#registry.ownerOf(run.command) !== run.owner) return;
    this.#outcomes.next(outcome);
  }

  #remember(command: CommandDefinition<Ctx>): void {
    // never listed: it would take a listed one's place
    if (!isListed(command)) return;
    const recents = [command.id, ...this.#recents.value.filter((id) => id !== command.id)].slice(
      0,
      this.#options.maxRecents ?? 5,
    );
    this.#recents.set(recents);
    try {
      this.#options.recents?.save(recents);
    } catch {
      // Recents are a convenience; a store that cannot save is not an error.
    }
  }

  /** Retired for good: the open invocation closes, a run is cancelled, browsing ends, `outcomes` completes. */
  protected override onRetire(): void {
    this.transactions.retire();
    for (const entry of this.#queue.entries) {
      entry.cancel();
      this.#queue.remove(entry);
    }
    this.#active.value?.close();
    this.#active.set(undefined);
    this.#browser.end();
    this.#outcomes.complete();
  }
}
