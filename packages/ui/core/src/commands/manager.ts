/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The command manager (commands §4): what is registered, what matches, what is open, what runs and what came of it,
// the menu's highlighted row, and the keys. Its parts: a pick (`picks.ts`), a run from its values to its end
// (`run-starter.ts`, its values `run-arguments.ts`), the lane (`run-queue.ts`), a group (`group.ts`), who is told
// (`outcome-reports.ts`).

import { derive, type Observable, type ReadonlyState, ReactiveModel, State } from '@molstar/core/reactive';
import { nearest } from '@molstar/core/util/nearest';
import { sameData } from '@molstar/core/util/object';
import type { ActionNow, ActionSource, CommandAction } from '../components/action/action.js';
import { isMac, isPlainChord, isSteppingKey, type KeyChord, type KeyEventLike } from '../keys/keys.js';
import { actionOf, followAction } from './actions.js';
import { completeArgs, runsAtOnce } from './arguments.js';
import { type CommandBrowse, CommandBrowser } from './browse.js';
import { type CatalogueArgument, type CatalogueEntry, describeFields } from './catalogue.js';
import { KeyContexts } from './contexts.js';
import { blockedNow, effectOf, refusalNow, saysAll, titleOf } from './definition.js';
import { type Failure, failure } from './failure.js';
import { fieldsOf } from './fields.js';
import { type GroupFrame, type GroupOptions, type GroupScope, openFrame, RunGroups } from './group.js';
import { errorMessage } from './invocation-model.js';
import type { CommandInvocation } from './invocation.js';
import { KeyIndex, Keymap } from './keymap.js';
import type { CommandManagerOptions, ManagerOptions } from './manager-options.js';
import { OutcomeReports } from './outcome-reports.js';
import { endOf, type OpenOptions, type OpenResult, Picks } from './picks.js';
import { type CommandMatch, type CommandQuery, isListed, queryCommands } from './query.js';
import { CommandRegistry, type LazyCommands, type LazyRegistration } from './registry.js';
import { RunArguments } from './run-arguments.js';
import { canCancel, type CommandRun, inLane, RunQueue } from './run-queue.js';
import { RunStarter } from './run-starter.js';
import { isOn } from './toggle.js';
import { Transactions } from './transactions.js';
import type {
  CommandArgs,
  CommandDefinition,
  CommandGroup,
  CommandGroupHooks,
  CommandOutcome,
  CommandPreset,
  CommandRefusal,
  CommandRunOptions,
  RunOutcome,
} from './types.js';
import { refusalOf } from './validate.js';

export type { AheadOf, CommandManagerOptions, RunAhead } from './manager-options.js';
export type { OpenedResult, OpenOptions, OpenResult } from './picks.js';
export type { CommandRun, CommandRunStatus } from './run-queue.js';

/** How a keydown is handled (commands §6.1). */
export interface HandleKeyOptions {
  /**
   * A plain key whose command cannot run is said (`outcomes`), once a press, and still not taken: the focus is in the
   * app, so the key was meant for it. Default false: a key from the page's body may be the page's.
   */
  readonly tell?: boolean;
}
const NotTold: HandleKeyOptions = {};

export class CommandManager<Ctx> extends ReactiveModel implements ActionSource {
  readonly #options: ManagerOptions<Ctx>;
  readonly #registry: CommandRegistry<Ctx>;
  /** Which key runs which command: the commands' own, the app's, the person's (commands §6.3). */
  readonly keymap: Keymap;
  /** The key contexts the app enters and leaves (commands §6.2): a command's `context` works only while it is active. */
  readonly contexts: KeyContexts = new KeyContexts();
  readonly #keys: KeyIndex<Ctx>;
  readonly #args: RunArguments<Ctx>;
  readonly #queue = new RunQueue<Ctx>();
  readonly #groups = new RunGroups<Ctx>({
    queue: this.#queue,
    run: (id, args, options, frame) => this.#run(id, args, options, frame),
    report: (outcome) => this.#reports.next(outcome),
    failure,
  });
  readonly #recents: State<readonly string[]>;
  readonly #reports: OutcomeReports<Ctx>;
  readonly #starter: RunStarter<Ctx>;
  readonly #picks: Picks<Ctx>;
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
  readonly transactions: Transactions = new Transactions({
    endGesture: (g, o) => this.endGesture(g, o),
    painted: () => this.#options.painted?.(),
    runs: this.#queue.runs,
  });

  constructor(options: CommandManagerOptions<Ctx>) {
    super();
    this.#options = { ...options, formats: options.formats ?? { get: () => undefined } };
    this.keymap = new Keymap(options.keymap);
    this.#keys = new KeyIndex(this.keymap);
    this.#registry = new CommandRegistry<Ctx>((gone) => this.#removed(gone));
    this.#args = new RunArguments<Ctx>(this.#options, this.#registry);
    this.#reports = new OutcomeReports<Ctx>(this.#registry);
    this.#browser = new CommandBrowser<Ctx>({
      context: options.context,
      preview: options.preview,
      delay: options.browseDelay ?? 80,
      blocked: this.#blocked,
      args: (c, ctx, offered) => {
        const { takes, values } = this.#args.start(c, { ctx, offered: this.#args.offeredTo(c, offered) });
        return completeArgs(takes, values);
      },
    });
    let saved: string[] = [];
    try {
      saved = options.recents?.load() ?? [];
    } catch {
      saved = [];
    }
    this.#recents = new State<readonly string[]>(saved);
    const parts = {
      options: this.#options,
      registry: this.#registry,
      args: this.#args,
      queue: this.#queue,
      reports: this.#reports,
      remember: (c: CommandDefinition<Ctx>) => this.#remember(c),
    };
    this.#starter = new RunStarter<Ctx>({
      ...parts,
      transactions: this.transactions,
      isRetired: () => this.isRetired,
      cancel: (id) => void this.cancel(id),
    });
    this.#picks = new Picks<Ctx>({
      ...parts,
      starter: this.#starter,
      browser: this.#browser,
      presets: (c) => this.#presets(c),
    });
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
    return this.#picks.active;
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
    return this.#reports.outcomes;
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
   * whose commands, at any depth, are all unlisted is left out (commands §4.3). `offered`: the values they would be
   * opened with, for why one cannot run.
   */
  children(id: string | undefined, offered?: CommandArgs): { groups: CommandGroup[]; commands: CommandMatch<Ctx>[] } {
    const { groups, commands } = this.#registry.children(id);
    return {
      groups: groups.length ? this.#listing(groups) : groups,
      commands: commands.filter(isListed).map((c) => this.#match(c, undefined, offered)),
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

  /** Why the command cannot run now (its `when`'s message, or the error it threw), if it cannot; with `given`, if any. */
  blocked(command: CommandDefinition<Ctx>, given?: CommandArgs): string | undefined {
    return blockedNow(command, this.#options.context, given);
  }

  /** A toggle's state now (commands §2.6); undefined for a command that has none, or whose `on` threw. */
  on(command: CommandDefinition<Ctx>, given?: CommandArgs): boolean | undefined {
    return isOn(command, this.#options.context.value, given);
  }

  /**
   * Every command as data (commands §4.9), listed or not, in the order registered: what an assistant, a script or a
   * page elsewhere can run by id, with what each takes and whether it can run now. `ctx`: judged in it instead of the
   * manager's. Nothing opens, runs, loads or is remembered by it. A command that throws is told without what threw. It
   * builds every command's params: for a program that asks, never for a view.
   */
  catalogue(ctx: Ctx = this.#options.context.value): CatalogueEntry[] {
    this.#registry.fresh();
    return this.#registry.commands.value.map((command) => {
      let args: readonly CatalogueArgument[] = [];
      let reason: string | undefined;
      let given: CommandArgs | undefined;
      try {
        const { takes, values } = this.#args.start(command, { ctx, offered: this.#args.sharedFor(command) });
        given = values;
        if (takes) {
          const refused = this.#args.refusedField(command, takes, values, ctx);
          args = describeFields(
            takes,
            values,
            command.fields,
            (name) => name === refused || (!!takes[name].required && values[name] === undefined),
          );
        }
        reason = refusalOf(command.when?.(ctx, values))?.message;
      } catch (e) {
        reason = errorMessage(e);
      }
      const on = isOn(command, ctx, given);
      return {
        id: command.id,
        title: command.title,
        ...(command.description ? { description: command.description } : {}),
        category: command.category,
        effect: effectOf(command),
        asks: !runsAtOnce(command),
        arguments: args,
        ...(saysAll(command) ? {} : { unloaded: true as const }),
        ...(on === undefined ? {} : { on }),
        ...(reason ? { reason } : {}),
        listed: isListed(command),
      };
    });
  }

  /**
   * Loads the part a command comes from (commands §4.2.1), if it is not: `catalogue` then tells what the command takes.
   * Never throws.
   */
  async load(id: string): Promise<{ ok: true } | Failure> {
    const command = this.get(id);
    if (!command) return this.#unknown(id);
    return (await this.#starter.load(command)) ?? { ok: true };
  }

  /** An unknown id in words, with the nearest there is (a typo). */
  #noCommand(id: string): string {
    const near = nearest(
      id,
      this.#registry.commands.value.map((c) => c.id),
    );
    return `No command "${id}"${near === undefined ? '.' : `: did you mean "${near}"?`}`;
  }

  /** An unknown id's failure: the app's words (`unknown`), else the nearest id. */
  async #unknown(id: string): Promise<Failure> {
    const said = await this.#options.unknown?.(id).catch(() => undefined);
    return { ok: false, code: 'not-found', message: said ?? this.#noCommand(id) };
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
    return this.#args.shared;
  }

  /** A group's shared value now: the person's pick, else its default; none for a group without one. */
  sharedValue(groupId: string): string | undefined {
    return this.#args.sharedValue(groupId);
  }

  /** Sets a group's shared value, for every command in it from now on. */
  setShared(groupId: string, value: string): void {
    this.#args.setShared(groupId, value);
  }

  // --- Finding (commands §4.3) ----------------------------------------------------------------------

  /**
   * What the typed text matches: recent commands (nothing typed), matches with presets, a direct alias. `offered`: as
   * for `children`; `group`: among the commands in it, at any depth, as if there were no other.
   */
  query(text: string, offered?: CommandArgs, group?: string): CommandQuery<Ctx> {
    this.#registry.fresh();
    return queryCommands(this.#registry.commands.value, text, {
      recents: this.#recents.value,
      byId: this.#registry.byId(),
      match: (c, preset) => this.#match(c, preset, offered),
      presets: (c) => this.#presets(c),
      priority: (c) => this.priority(c),
      ...(group === undefined ? {} : { within: (c) => this.inGroup(c, group) }),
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

  #match(command: CommandDefinition<Ctx>, preset?: CommandPreset, offered?: CommandArgs): CommandMatch<Ctx> {
    const given = preset ? { ...offered, ...preset.values } : offered;
    const blocked = this.blocked(command, given);
    const on = this.on(command, given);
    return {
      command,
      ...(blocked ? { blocked } : {}),
      ...(on === undefined ? {} : { on }),
      ...(preset ? { preset } : {}),
    };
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
        const params = command.params?.(ctx, {});
        const field = params && fieldsOf(params, this.#options.readParam, command)[name];
        read = {
          ctx,
          // a value as a row (commands §5.6): a preset that sets that param, its id one no own preset has
          rows:
            field?.kind === 'select'
              ? field.options.map(({ value, label }) => ({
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
   * The menu's highlighted row (commands §4.5): a command that runs at once and can is previewed and counted after
   * `browseDelay`, for that row only; a move of the highlight (or none) aborts that and clears the preview. `offered`:
   * what it would be opened with.
   */
  browse(id: string | undefined, offered?: CommandArgs): void {
    this.#browser.browse(id === undefined ? undefined : this.get(id), offered);
  }

  // --- Opening and running (commands §4.4) ------------------------------------------------------------

  /**
   * Opens a command: its invocation, or its run at once when it does not ask (commands §2.1), each with the same
   * arguments (§2.5). Refused while the open invocation runs, for a lane command while the lane is busy (commands §4.7),
   * and when the command cannot run: told to `outcomes` too (§4.10). A stub that does not say what it takes is loaded
   * first (§4.2.1). Never throws.
   */
  open(id: string, how: OpenOptions = {}): OpenResult<Ctx> {
    const command = this.get(id);
    if (!command) return { kind: 'blocked', reason: this.#noCommand(id) };
    const r = this.#picks.open(command, how);
    if (r.kind === 'blocked') this.#reports.refused(command, { code: 'blocked', message: r.reason }, how.shows);
    return r;
  }

  /** Closes the open invocation, and drops what still loads to open. False while it runs: cancel it instead. */
  close(): boolean {
    return this.#picks.close();
  }

  /**
   * Cancels a run (an explicit act): the one with `id` (from `runs`), else the open invocation's, else the pick that
   * still loads, else the one holding the lane. Its outcome follows when it settles. False: there is none, or it runs and
   * cannot stop (`cancellable`).
   */
  cancel(id?: number): boolean {
    const entry =
      id !== undefined ? this.#queue.entries.find((e) => e.id === id) : (this.#picks.entry ?? this.#queue.laneHead);
    if (!entry || !canCancel(entry)) return false;
    this.#queue.cancelling(entry);
    entry.cancel();
    return true;
  }

  // --- Actions (commands §7) ----------------------------------------------------------------------------

  /** What an action that names a command is now (`ActionSource`); it may make lazy commands: for an event. */
  resolve(action: CommandAction): ActionNow | undefined {
    const command = this.get(action.command);
    if (!command || !this.#offered(command, action.values)) return undefined;
    return actionOf(this, command, action, this.activity(action).value);
  }

  /**
   * Whether the command is registered and has what the values name (commands §7): what a control of the app's own asks
   * before it is drawn, when its press leads to a command that may lead nowhere here.
   */
  offers(id: string, values: CommandArgs = {}): boolean {
    const command = this.get(id);
    return !!command && this.#offered(command, values);
  }

  #offered(command: CommandDefinition<Ctx>, values: CommandArgs = {}): boolean {
    return command.offers?.(values, this.#options.context.value) ?? true;
  }

  /** The same, followed (`ActionSource`): it makes none, and wants them while it is followed. */
  follow(action: CommandAction, fn: (now: ActionNow | undefined) => void): () => void {
    return followAction(this, action, fn);
  }

  /**
   * A press on a part that names the command (commands §7): the person's run with these values, waiting its turn in the
   * lane, told when it cannot; refused while the same one runs or waits. A command that asks opens its form only where
   * a value it needs is left.
   */
  press(id: string, values?: CommandArgs): void {
    const command = this.get(id);
    if (!command) return;
    if (this.stillRunning(id, values)) {
      this.#reports.refused(command, { code: 'blocked', message: `${titleOf(command)} is still running.` });
      return;
    }
    const r = this.#picks.open(command, { press: true, ...(values ? { values } : {}) });
    if (r.kind === 'blocked') this.#reports.refused(command, { code: 'blocked', message: r.reason });
  }

  /**
   * Whether a press of the command with these values would be refused as the same one again (commands §7): one waits for
   * its part, or a lane command runs or waits, whoever asked. Not a `history` one: the lane refuses it while anything
   * runs (§4.7). A part that is inert while its action works asks this, so it never refuses what the manager would take.
   */
  stillRunning(id: string, values?: CommandArgs): boolean {
    const runs = this.#queue.entries.filter((e) => e.command.id === id && e.args);
    const command = runs.length ? this.registered(id) : undefined;
    if (!command) return false;
    const effect = effectOf(command);
    if (!command.load && (!inLane(effect) || effect === 'history')) return false;
    const args = this.#args.now(command, values ?? {});
    return runs.some((e) => e.command === command && sameData(e.args, args));
  }

  /**
   * The run of what an action names, while it is in flight, whoever started it (commands §4.7); a quiet one is none. The
   * same on the values its `about` names; without it on every value, as a second press is judged (`stillRunning`). Of
   * several the one that runs, else the first. Made once by what shows it, not at each render.
   */
  activity(action: CommandAction): ReadonlyState<CommandRun<Ctx> | undefined> {
    const { command: id, values = {}, about } = action;
    // a run is judged once for its args: what the command starts with may follow what the run changes
    const judged = new WeakMap<CommandArgs, boolean>();
    const same = ({ command, args }: CommandRun<Ctx>) => {
      if (about) return about.every((k) => sameData(args?.[k], values[k]));
      if (!args) return false;
      let is = judged.get(args);
      if (is === undefined) judged.set(args, (is = sameData(args, this.#args.now(command, values))));
      return is;
    };
    return derive(this.runs, (runs) => {
      let first: CommandRun<Ctx> | undefined;
      for (const r of runs) {
        if (r.command.id !== id || r.quiet || !same(r)) continue;
        if (r.status === 'running') return r;
        first ??= r;
      }
      return first;
    });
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
    this.#reports.gestureEnded(gesture);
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

  #runOnce(id: string, args: object, options: CommandRunOptions, frame: GroupFrame | undefined): Promise<RunOutcome> {
    const command = this.get(id);
    if (!command) return this.#unknown(id);
    return this.#starter.start(command, args, options, { ...(frame ? { frame } : {}) });
  }

  /**
   * Whether a host's `run` of the command would start now (commands §4.6): its `when`, and for a `history` command the
   * lane (§4.7); a lane command behind a busy lane is available (it queues). `undefined` for an unknown id. `given`: the
   * values the run would be given.
   */
  describe(
    id: string,
    given?: CommandArgs,
  ): { available: true } | { available: false; reason: string; detail?: CommandRefusal } | undefined {
    const command = this.get(id);
    if (!command) return undefined;
    const blocked = refusalNow(command, this.#options.context, given);
    if (blocked) {
      const { message, detail } = blocked;
      return { available: false, reason: message, ...(detail ? { detail: { message, ...detail } } : {}) };
    }
    const refused = this.#starter.laneRefusal(command, undefined);
    return refused ? { available: false, reason: refused } : { available: true };
  }

  // --- Keys (commands §6.1) ---------------------------------------------------------------------------

  /**
   * Runs a command's key from a keydown the host forwards while the menu is closed; true when it took the event. A
   * refused command is a `blocked` outcome; a plain key of one is not taken, and said only with `tell`. Among the commands on its
   * key: element scopes, then the active contexts, then global (commands §6.2). A repeat is only a command's that
   * `repeats`, and that took the press.
   */
  handleKey(e: KeyEventLike, mac = isMac(), how: HandleKeyOptions = NotTold): boolean {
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
    const repeats = !!command.repeats && runsAtOnce(command);
    // Held, it is its press's command only: with Ctrl released, a held Ctrl+Z repeats as z, another command's key.
    if (e.repeat && (!repeats || key !== this.#pressedKey || command.id !== this.#pressedId)) return false;
    // A repeat while the run before goes on is taken and dropped: a slow run never piles up behind a held key. Asked
    // before `when`, which may refuse because of that run: the key is the run's still, not the page's.
    if (e.repeat && this.#held.has(command.id)) return true;
    // A plain key (an arrow: the next page) is ambient: where its command cannot run, the key is not taken.
    if (isPlainChord(hit.chord)) {
      const reason = this.blocked(command);
      if (reason) {
        // one that moves or scrolls where nothing takes it is left without a word
        if (how.tell && !e.repeat && !isSteppingKey(hit.chord.key))
          this.#reports.refused(command, { code: 'blocked', message: reason });
        return false;
      }
    }
    if (!e.repeat && repeats) {
      this.#pressedKey = key;
      this.#pressedId = command.id;
    }
    const r = this.#picks.open(command, { repeat: !!e.repeat });
    // A refusal is said at the press, not again at each repeat (one that loads first says its own).
    if (r.kind === 'blocked' && !e.repeat) this.#reports.refused(command, { code: 'blocked', message: r.reason });
    if ((r.kind === 'ran' || r.kind === 'loading') && repeats) {
      // the run's end, also of one that had to load first: not its start
      const end = endOf(r);
      this.#held.set(command.id, end);
      void end.finally(() => {
        if (this.#held.get(command.id) === end) this.#held.delete(command.id);
      });
    }
    return true;
  }

  // --- Internals -------------------------------------------------------------------------------------

  /** Commands going away: a run of theirs is cancelled (it reports to no one), their invocation closed. */
  #removed(gone: ReadonlySet<CommandDefinition<Ctx>>): void {
    for (const entry of this.#queue.entries) {
      if (!gone.has(entry.command)) continue;
      entry.cancel();
      this.#queue.remove(entry);
    }
    this.#picks.removed(gone);
    const browsed = this.#browser.command;
    if (browsed && gone.has(browsed)) this.#browser.end();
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
    this.#picks.dropPending();
    for (const entry of this.#queue.entries) {
      entry.cancel();
      this.#queue.remove(entry);
    }
    this.#picks.retire();
    this.#browser.end();
    this.#reports.complete();
  }
}
