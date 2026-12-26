/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The command manager (commands §4): what is registered, what matches, what is open, what runs and what came of it,
// the menu's highlighted row, and the keys. A host's `run` and the lane are §4.6–4.7 (`run-queue.ts`), a group
// `group.ts`.

import { derive, type Observable, type ReadonlyState, ReactiveModel, State, Subject } from '@molstar/core/reactive';
import { nearest } from '@molstar/core/util/nearest';
import { sameData } from '@molstar/core/util/object';
import type { ActionNow, ActionSource, CommandAction } from '../components/action/action.js';
import { actionOf, followAction } from './actions.js';
import { type CatalogueArgument, type CatalogueEntry, describeFields, isBlank } from './catalogue.js';
import {
  type ArgsStart,
  completeArgs,
  missingArg,
  readFormats,
  runsAtOnce,
  startArgs,
  type StartSource,
} from './arguments.js';
import { type CommandBrowse, CommandBrowser } from './browse.js';
import { KeyContexts } from './contexts.js';
import { type Fields, fieldsOf, type ParamReader } from './fields.js';
import { CommandInvocation } from './invocation.js';
import { errorMessage } from './invocation-model.js';
import { isMac, isPlainChord, type KeyChord, type KeyEventLike } from '../keys/keys.js';
import { KeyIndex, Keymap, type KeymapOptions } from './keymap.js';
import { type CommandMatch, type CommandQuery, isListed, queryCommands } from './query.js';
import { CommandRegistry, type LazyCommands, type LazyRegistration } from './registry.js';
import { type GroupFrame, type GroupOptions, type GroupScope, openFrame, RunGroups } from './group.js';
import { canCancel, type CommandRun, inLane, type RunEntry, RunQueue, waitTurn } from './run-queue.js';
import { Transactions } from './transactions.js';
import { refusalOf } from './validate.js';
import { isOn } from './toggle.js';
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
  PreviewSink,
  RecentsStore,
  CommandRunOptions,
  RunOutcome,
} from './types.js';

export type { CommandRun, CommandRunStatus } from './run-queue.js';

export interface CommandManagerOptions<Ctx> {
  /** What commands see: the app, the selection, the focused view… */
  context: ReadonlyState<Ctx>;
  /** The app's named input types (commands §2.2). None: a field that names one is plain text. */
  formats?: CommandFormats<Ctx>;
  /**
   * Reads what a command's `params` gives that is no field (commands §2.7): `paramField` of `forms/param-fields` for
   * core's `ParamDefinition`. None: commands say what they take as fields.
   */
  readParam?: ParamReader;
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
  /**
   * The app's words for an id nothing is registered under ("the feature Focus brings it"; commands §4.6): asked for when
   * a run or a load names one, never at the start. None, or nothing given: the nearest id there is.
   */
  unknown?(id: string): Promise<string | undefined>;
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
  /**
   * Resolves once what shows now is painted (commands §4.7): what a press shows is seen before its lane run starts, which
   * may hold the page. A page's is `pagePainted` (`dom/painted`). None, or nothing given: no run waits (Node, a hidden
   * tab). It must end: the lane waits for it.
   */
  painted?(): Promise<void> | undefined;
  /**
   * What the host does for a run before it waits for the lane (commands §4.7): a file read, a wait for another run.
   * Asked of every run, however it was started, but a group's or a dry one; nothing: the run goes on at once.
   */
  ahead?(run: RunAhead<Ctx>): AheadOf | undefined;
  /** Whether something named in `given` is not there yet and on its way: a command whose part loads is not refused for it. */
  awaited?(command: CommandDefinition<Ctx>, given: CommandArgs, options: CommandRunOptions): boolean;
}

/** A run about to start (`CommandManagerOptions.ahead`). */
export interface RunAhead<Ctx> {
  readonly command: CommandDefinition<Ctx>;
  /** Its arguments as given: before the command's defaults and formats. */
  readonly given: CommandArgs;
  readonly options: CommandRunOptions;
  /** Its arguments whole, checked; none when it is refused as it stands. Made when asked for. */
  prepare(): CommandArgs | undefined;
}

/** The most times one run runs (`AheadOf.again`). */
const MaxRuns = 100;

/** How long a stopped run has to take back what it did (`AheadOf.again`), in ms: then it is given up. */
const StopMs = 5000;

/** What a host does before a run waits for the lane, and after it. */
export interface AheadOf {
  /**
   * What it gives is added to the run's options; a throw refuses the run. `signal`: the run was stopped; `cancel` stops
   * it, as `CommandManager.cancel` does, until it is over.
   */
  start(signal: AbortSignal, cancel: () => void): Promise<object | undefined>;
  /**
   * After the run: options run it once more (`MaxRuns` in all). Stopped meanwhile, it ends once what the run did is
   * taken back, then the run is answered as stopped; one that does not end is given up (`StopMs`).
   */
  again?(signal: AbortSignal, cancel: () => void): Promise<object | undefined>;
  /** The run is over, with what came of it. */
  ended(outcome: RunOutcome): void;
}

/** What a command is opened with (commands §4.4). */
export interface OpenOptions {
  /** Words typed after its alias, read into its fields (commands §3.6). */
  tail?: string;
  /** One of its ways in, by id: its values, under `values`. */
  preset?: string;
  /** Values meant for it (the row it is for): a form starts with those that fit, a run with one that does not fails. */
  values?: CommandArgs;
  /** The caller says a refusal itself (a menu's row, a button): `outcomes` tells it with `open` (commands §4.10). */
  shows?: boolean;
  /** Values for whichever command takes them (the item the menu was opened for): left out where it does not. */
  offered?: CommandArgs;
}

export type OpenResult<Ctx> =
  | { kind: 'form'; invocation: CommandInvocation<Ctx> }
  | { kind: 'ran'; result: Promise<CommandResult | undefined> }
  | { kind: 'blocked'; reason: string }
  /**
   * A stub that does not ask, or does not say what it takes: its part loads, then it is opened (commands §4.2.1), as
   * `result` says.
   */
  | { kind: 'loading'; result: Promise<OpenedResult<Ctx>> }
  /** What loaded was left before it opened (closed, cancelled, something else picked): nothing to say of it. */
  | { kind: 'dropped' };

/** What came of an open once nothing loads. */
export type OpenedResult<Ctx> = Exclude<OpenResult<Ctx>, { kind: 'loading' }>;

/** Who a settled run reports to: its command and the registration it ran under. */
type Reporter<Ctx> = Pick<RunEntry<Ctx>, 'command' | 'owner'>;

const effectOf = <Ctx>(c: CommandDefinition<Ctx>) => c.effect ?? 'commit';
const titleOf = <Ctx>(c: CommandDefinition<Ctx>) => c.title.replace(/…$/, '');
type Failure = Extract<RunOutcome, { ok: false }>;
/** Whether `outcomes` tells of a run: a person's (commands §4.10). */
const isTold = (o: CommandRunOptions) => o.origin === 'person' && !o.quiet && !o.dryRun;
/** A person's pick that waits for its part (commands §4.2.1): it ends once, loaded or left. */
class PendingPick {
  readonly ended: Promise<'loaded' | 'dropped'>;
  #end!: (how: 'loaded' | 'dropped') => void;
  #over = false;

  constructor(
    readonly command: CommandDefinition<any>,
    /** A press's that runs at once (commands §7): another press leaves it. */
    readonly press: boolean,
    /** Its run, listed while it loads. */
    readonly entry: RunEntry<any>,
    private readonly onEnd: (how: 'loaded' | 'dropped') => void,
  ) {
    this.ended = new Promise((resolve) => {
      this.#end = resolve;
    });
  }

  end(how: 'loaded' | 'dropped'): void {
    if (this.#over) return;
    this.#over = true;
    this.onEnd(how);
    this.#end(how);
  }
}

/** How a run of the manager's own starts (`#start`): beside what its caller's options say. */
interface StartHow<Ctx> {
  readonly offered?: CommandArgs;
  /** A person's pick, kept in the recents. */
  readonly remember?: boolean;
  readonly frame?: GroupFrame;
  /** A press's, not a held key's repeat: its answer is painted before it starts (commands §4.7). */
  readonly pressed?: boolean;
  /** Its entry, listed while its part loaded. */
  readonly entry?: RunEntry<Ctx>;
  /** What the host does before it, asked already (a form's). */
  readonly ahead?: AheadOf;
}

/** What a pick is opened with, inside (`#open`). */
interface PickHow<Ctx> extends OpenOptions {
  /** A part's press (commands §7). */
  readonly press?: boolean;
  /** A held key's repeat (commands §6.1). */
  readonly repeat?: boolean;
  readonly entry?: RunEntry<Ctx>;
}

/** The end of the run of a pick that ran, also of one that loaded first; at once when that asks or is refused. */
const endOf = (r: Extract<OpenResult<any>, { kind: 'ran' | 'loading' }>): Promise<unknown> =>
  r.kind === 'ran' ? r.result : r.result.then((then) => (then.kind === 'ran' ? then.result : undefined));

/** Whether the definition says what the command takes: not a stub without `params` (commands §4.2.1). */
/** What `work` comes to, or undefined when it has not in `ms`. */
function atMost<T>(work: Promise<T>, ms: number): Promise<T | undefined> {
  let timer: ReturnType<typeof setTimeout> | undefined;
  const late = new Promise<undefined>((resolve) => {
    timer = setTimeout(() => resolve(undefined), ms);
  });
  return Promise.race([work, late]).finally(() => clearTimeout(timer));
}

const saysAll = (c: CommandDefinition<any>) => !c.load || !!c.params;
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
  readonly #options: CommandManagerOptions<Ctx> & { readonly formats: CommandFormats<Ctx> };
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
    this.#browser = new CommandBrowser<Ctx>({
      context: options.context,
      preview: options.preview,
      delay: options.browseDelay ?? 80,
      blocked: this.#blocked,
      args: (c, ctx, offered) => {
        const { takes, values } = this.#startArgs(c, { ctx, offered: this.#offeredTo(c, offered) });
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
    // `#refusal`'s message without its object: every keydown on a bound key asks (commands §6.1, allocates nothing)
    try {
      const answer = command.when?.(this.#options.context.value, given);
      return answer === true || !answer ? undefined : typeof answer === 'string' ? answer : answer.message;
    } catch (e) {
      return errorMessage(e);
    }
  }

  /** A toggle's state now (commands §2.6); undefined for a command that has none, or whose `on` threw. */
  on(command: CommandDefinition<Ctx>, given?: CommandArgs): boolean | undefined {
    return isOn(command, this.#options.context.value, given);
  }

  /** What a command starts with (commands §2.5), its params read as the app has them read. */
  #startArgs(command: CommandDefinition<Ctx>, source: Omit<StartSource<Ctx>, 'read'>): ArgsStart {
    const read = this.#options.readParam;
    return startArgs(command, read ? { ...source, read } : source);
  }

  /** The argument a run with nothing given is refused for (its `required`, its format, `check`): required then, for certain. */
  #refusedField(command: CommandDefinition<Ctx>, takes: Fields, values: object, ctx: Ctx): string | undefined {
    try {
      const missing = missingArg(takes, values as CommandArgs);
      if (missing) return missing.field;
      const args = completeArgs(takes, values as Record<string, unknown>);
      return (
        readFormats(command, this.#options.formats, args, ctx)?.field ?? refusalOf(command.check?.(args, ctx))?.field
      );
    } catch {
      return undefined;
    }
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
        const { takes, values } = this.#startArgs(command, { ctx, offered: this.#sharedFor(command) });
        given = values;
        if (takes) {
          const refused = this.#refusedField(command, takes, values, ctx);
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
    return (await this.#load(command)) ?? { ok: true };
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

  /** Why a stub's part did not load; none once it is there, the command whole. */
  async #load(command: CommandDefinition<Ctx>): Promise<Failure | undefined> {
    if (!command.load) return undefined;
    try {
      await command.load();
    } catch (e) {
      return failure(e);
    }
    // loaded, it says no more that it loads; gone meanwhile (its owner removed), there is nothing to run
    if (this.get(command.id) === command && !('load' in command && command.load)) return undefined;
    return { ok: false, code: 'failed', message: `${titleOf(command)} did not load.` };
  }

  /** Its `when`'s refusal with its `detail` (commands §4.6), or the error it threw. */
  #refusal(command: CommandDefinition<Ctx>, given?: CommandArgs): ReturnType<typeof refusalOf> {
    try {
      return refusalOf(command.when?.(this.#options.context.value, given));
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

  /**
   * What a command is offered: its groups' shared values, and what the caller offers over them; not to one that takes no
   * `params` (commands §2.5): nothing says that it knows them.
   */
  #offeredTo(command: CommandDefinition<Ctx>, offered: CommandArgs | undefined): CommandArgs {
    return { ...this.#sharedFor(command), ...(command.params ? offered : undefined) };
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
    const r = this.#open(command, how);
    if (r.kind === 'blocked') this.#refused(command, { code: 'blocked', message: r.reason }, how.shows);
    return r;
  }

  /** `press`: a part's (§7), asking in a form only where a needed value is left; else it waits its turn, as a `run`. */
  #open(command: CommandDefinition<Ctx>, how: PickHow<Ctx>): OpenResult<Ctx> {
    const runs = !!how.press && (runsAtOnce(command) || !this.#lacks(command, how.values ?? {}));
    const { tail, preset } = how;
    const way = preset === undefined ? undefined : this.#presets(command).find((p) => p.id === preset);
    if (preset !== undefined && !way) return { kind: 'blocked', reason: `${command.title} has no "${preset}".` };
    const given = { ...way?.values, ...how.values };
    const atOnce = runs || runsAtOnce(command);
    // the lane is asked of a whole command: a stub loads beside it
    const loads = !!command.load && atOnce;
    const lane = !loads && inLane(effectOf(command));
    const busy = runs ? undefined : (this.#inFlight() ?? (lane ? this.#queue.laneHead : undefined));
    if (busy) return { kind: 'blocked', reason: `${titleOf(busy.command)} is still running.` };
    const refused = loads ? undefined : this.#laneRefusal(command, undefined);
    if (refused) return { kind: 'blocked', reason: refused };
    const ctx = this.#options.context.value;
    const blocked = this.blocked(command, { ...how.offered, ...given });
    if (blocked) return { kind: 'blocked', reason: blocked };
    // refused for its values, it loads, closes and drops nothing, and its run says why (asked only where that matters)
    const changes = loads || this.#pending.size > 0 || !!this.#active.value || !!this.#browser.browsing.value;
    if (atOnce && changes && saysAll(command) && !('args' in this.#prepare(command, given, how.offered, ctx)))
      return { kind: 'ran', result: this.#runNow(command, given, how) };
    if (!atOnce) {
      try {
        this.#startArgs(command, { ctx, offered: this.#offeredTo(command, how.offered), given });
      } catch (e) {
        return { kind: 'blocked', reason: errorMessage(e) };
      }
    }
    // one pick at a time: what still loads gives way to it; only presses that run wait beside each other
    this.#dropPending((p) => !(runs && p.press));
    if (loads) return { kind: 'loading', result: this.#openLoaded(command, given, how) };
    this.#browser.end();
    this.#closeActive();
    if (atOnce) return { kind: 'ran', result: this.#runNow(command, given, how) };
    const options = this.#options;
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
        offered: this.#offeredTo(command, how.offered),
        given,
        ...(options.readParam ? { readParam: options.readParam } : {}),
        handOver: () => {
          const { ahead, start } = this.#handOver(command, how.offered, invocation);
          if (!ahead) return false;
          this.#active.set(undefined);
          start();
          return true;
        },
        onRun: (signal) => {
          const stub = command.load !== undefined;
          const first = stub ? this.#loaded(command) : this.#beforeRun(command);
          if (!first) return enter(signal);
          const entry = list(signal, stub ? 'loading' : 'queued');
          return waitTurn(first, signal).then(async (ok) => {
            if (!ok) throw new Error('Aborted.');
            await first;
            const args = invocation.args();
            const blocked = this.blocked(command, args);
            if (blocked) throw new Error(blocked);
            // the loaded command's own check: the stub may have had none
            const problem = stub ? refusalOf(command.check?.(args, options.context.value)) : undefined;
            if (problem) throw new Error(problem.message);
            return enter(signal, entry);
          });
        },
        runOptions: { origin: 'person', onProgress: (p) => this.#progress(this.#entryOf(invocation), p) },
        onSettled: (outcome) => this.#settled(invocation, outcome),
      });
    } catch (e) {
      return { kind: 'blocked', reason: errorMessage(e) };
    }
    const list = (signal: AbortSignal, before?: 'loading' | 'queued') => {
      const paint = this.#painted(command);
      return this.#queue.add(
        {
          command,
          args: invocation.args(),
          effect: effectOf(command),
          owner: this.#registry.ownerOf(command),
          invocation,
          signal,
          cancel: () => invocation.cancel(),
          ...(paint ? { paint } : {}),
        },
        before,
      );
    };
    const enter = (signal: AbortSignal, listed?: RunEntry<Ctx>): void | Promise<void> => {
      // The menu's path follows the lane's rules too (§4.7): history refused while the lane is busy; a queued
      // run asks `when` again at its turn. A refusal fails the run and the form shows why.
      const refused = this.#laneRefusal(command, undefined);
      if (refused) return Promise.reject(new Error(refused));
      if (listed) this.#queue.join(listed, invocation.args());
      const entry = listed ?? list(signal);
      if (entry.status === 'running') return undefined;
      return waitTurn(entry.turn, signal).then((ok) => {
        if (!ok) throw new Error('Aborted.');
        const blocked = this.blocked(command, invocation.args());
        if (blocked) throw new Error(blocked);
      });
    };
    this.#active.set(invocation);
    return { kind: 'form', invocation };
  }

  /** What the host does before a form's run (§4.7), and that run as any other: the form is closed. */
  #handOver(command: CommandDefinition<Ctx>, offered: CommandArgs | undefined, invocation: CommandInvocation<Ctx>) {
    const args = invocation.args();
    const options = { origin: 'person' };
    const ahead = command.load ? undefined : this.#ahead(command, args, options, offered);
    const how = { remember: true, pressed: true, ...(offered ? { offered } : {}), ...(ahead ? { ahead } : {}) };
    return { ahead, start: () => void this.#start(command, args, options, how) };
  }

  #ahead(
    command: CommandDefinition<Ctx>,
    given: CommandArgs,
    options: CommandRunOptions,
    offered: CommandArgs | undefined,
  ): AheadOf | undefined {
    return this.#options.ahead?.({
      command,
      given,
      options,
      prepare: () => {
        const r = this.#prepare(command, given, offered, this.#options.context.value);
        return 'args' in r ? r.args : undefined;
      },
    });
  }

  /** The picks that still load (§4.2.1), the last one last: every way out goes through its `end`. */
  readonly #pending = new Set<PendingPick>();

  #dropPending(which: (p: PendingPick) => boolean = () => true): void {
    for (const p of [...this.#pending]) if (which(p)) p.end('dropped');
  }

  /** Loads the part, then opens the command, whole now, as any (§4.2.1): it asks, fills in and checks as it will next. */
  async #openLoaded(
    command: CommandDefinition<Ctx>,
    given: CommandArgs,
    how: PickHow<Ctx>,
  ): Promise<OpenedResult<Ctx>> {
    const args = this.#argsNow(command, given, how.offered);
    const entry = this.#enlist(command, args, { origin: 'person' }, { pressed: !how.repeat }, 'loading');
    const pending = new PendingPick(command, !!how.press, entry, (end) => {
      this.#pending.delete(pending);
      if (end === 'dropped') this.#queue.remove(entry);
    });
    entry.signal!.addEventListener('abort', () => pending.end('dropped'), { once: true });
    this.#pending.add(pending);
    const load = this.#load(command).then((failed) => {
      pending.end('loaded');
      return failed;
    });
    // left while it loads: said at once, not when the part lands (which nobody waits for any more)
    if ((await pending.ended) === 'dropped') {
      this.#refused(command, aborted, how.shows);
      return { kind: 'dropped' };
    }
    const failed = await load;
    if (failed) {
      this.#queue.remove(entry);
      this.#refused(command, failed, how.shows);
      return { kind: 'blocked', reason: failed.message };
    }
    const r = this.#open(command, { ...how, entry }) as OpenedResult<Ctx>;
    // it asks, or cannot run: nothing of it runs
    if (r.kind !== 'ran') this.#queue.remove(entry);
    if (r.kind === 'blocked') this.#refused(command, { code: 'blocked', message: r.reason }, how.shows);
    return r;
  }

  /** Loads the part for a form's run, then waits for what waits before the whole command; rejects saying why not. */
  async #loaded(command: CommandDefinition<Ctx>): Promise<void> {
    const failed = await this.#load(command);
    if (failed) throw new Error(failed.message);
    await this.#beforeRun(command);
  }

  /** Closes the open invocation, and drops what still loads to open. False while it runs: cancel it instead. */
  close(): boolean {
    this.#dropPending();
    return this.#closeActive();
  }

  #closeActive(): boolean {
    const active = this.#active.value;
    if (!active) return true;
    if (this.#inFlight()) return false;
    active.close();
    this.#active.set(undefined);
    return true;
  }

  /**
   * Cancels a run (an explicit act): the one with `id` (from `runs`), else the open invocation's, else the pick that
   * still loads, else the one holding the lane. Its outcome follows when it settles. False: there is none, or it runs and
   * cannot stop (`cancellable`).
   */
  cancel(id?: number): boolean {
    const entry =
      id !== undefined
        ? this.#queue.entries.find((e) => e.id === id)
        : (this.#entryOf(this.#active.value) ?? [...this.#pending].at(-1)?.entry ?? this.#queue.laneHead);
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
      this.#refused(command, { code: 'blocked', message: `${titleOf(command)} is still running.` });
      return;
    }
    const r = this.#open(command, { press: true, ...(values ? { values } : {}) });
    if (r.kind === 'blocked') this.#refused(command, { code: 'blocked', message: r.reason });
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
    const args = this.#argsNow(command, values ?? {});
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
      if (is === undefined) judged.set(args, (is = sameData(args, this.#argsNow(command, values))));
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

  /** The arguments a run would get now (commands §2.5); those given where it does not say what it takes, or throws. */
  #argsNow(command: CommandDefinition<Ctx>, given: CommandArgs, offers?: CommandArgs): CommandArgs {
    if (!saysAll(command)) return given;
    try {
      const offered = this.#offeredTo(command, offers);
      const { takes, values } = this.#startArgs(command, { ctx: this.#options.context.value, offered, given });
      return completeArgs(takes, values);
    } catch {
      return given;
    }
  }

  /**
   * Whether a command that asks lacks a value it needs, or starts at one it refuses. A given one it refuses is none it
   * lacks: the run fails and says why (§2.5).
   */
  #lacks(command: CommandDefinition<Ctx>, given: CommandArgs): boolean {
    const ctx = this.#options.context.value;
    try {
      const start = this.#startArgs(command, { ctx, offered: this.#offeredTo(command, undefined), given });
      const { takes, values } = start;
      if (!takes || start.problem) return false;
      const refused = this.#refusedField(command, takes, values, ctx);
      if (refused !== undefined) return given[refused] === undefined;
      const args = completeArgs(takes, values);
      return Object.entries(takes).some(
        ([name, f]) => !f.optional && !f.hidden && given[name] === undefined && isBlank(args[name]),
      );
    } catch {
      return true;
    }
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
    if (this.#gestureTold?.gesture === gesture) this.#gestureTold = undefined;
    this.#options.endGesture?.(gesture, { discard: options.discard === true });
  }

  /** What the last gesture was told of its refused runs: a drag that is refused is told so once, not at each frame. */
  #gestureTold: { readonly gesture: string; readonly told: Set<string> } | undefined;

  /** Whether the gesture was told already that this command is refused so (§4.10); notes it. */
  #toldInGesture(command: CommandDefinition<Ctx>, r: Failure, gesture: string | undefined): boolean {
    if (gesture === undefined) return false;
    if (this.#gestureTold?.gesture !== gesture) this.#gestureTold = { gesture, told: new Set() };
    const { told } = this.#gestureTold!;
    // not its words: they may name the value, another at each frame
    const key = `${command.id}|${r.code}`;
    if (told.has(key)) return true;
    told.add(key);
    return false;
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
    return this.#start(command, args, options, { ...(frame ? { frame } : {}) });
  }

  /**
   * One run from its values to its end, whoever asked and however (commands §2.5, §4.6): what waits before it, its
   * arguments built and checked, the lane's refusal, then the run. What waits first is listed meanwhile (§4.7).
   */
  async #start(
    command: CommandDefinition<Ctx>,
    given: object,
    options: CommandRunOptions,
    how: StartHow<Ctx>,
  ): Promise<RunOutcome> {
    const { signal, dryRun } = options;
    let { entry, ahead } = how;
    const over = <R extends RunOutcome>(r: R): R => {
      ahead?.ended(r);
      return r;
    };
    // a person's run is told however it ends; a host's or a script's its caller only (commands §4.10)
    const told = isTold(options) && !how.frame;
    const refuse = (r: Failure): Failure => {
      if (entry) this.#queue.remove(entry);
      if (told && !this.#toldInGesture(command, r, options.gesture)) this.#refused(command, r);
      return over(r);
    };
    if (signal?.aborted) return refuse(aborted);
    if (command.load) {
      // what the stub refuses already loads nothing (§4.2.1); then the whole command goes on as any
      let args = given as CommandArgs;
      if (saysAll(command)) {
        const early = this.#prepare(command, given, how.offered, this.#options.context.value);
        if ('args' in early) args = early.args;
        else if (early.code !== 'not-found' || !this.#options.awaited?.(command, args, options)) return refuse(early);
      } else {
        const early = this.#refusal(command, given as CommandArgs);
        if (early) return refuse({ ok: false, code: 'blocked', ...early });
      }
      const load = this.#load(command);
      // a dry run changes nothing: it is not listed
      if (!dryRun) entry ??= this.#enlist(command, args, options, how, 'loading');
      if (entry && !(await waitTurn(load, entry.signal!))) return refuse(aborted);
      const failed = await load;
      if (failed) return refuse(failed);
    }
    if (!dryRun && !how.frame) ahead ??= this.#ahead(command, given as CommandArgs, options, how.offered);
    if (ahead) {
      const args = this.#argsNow(command, given as CommandArgs, how.offered);
      entry ??= this.#enlist(command, args, options, how, 'loading');
      const { id } = entry;
      const started = ahead.start(entry.signal!, () => void this.cancel(id));
      // (stopped before it could be waited for: nobody reads why it ended)
      started.catch(() => undefined);
      if (!(await waitTurn(started, entry.signal!))) return refuse(aborted);
      try {
        options = { ...options, ...(await started) };
      } catch (e) {
        return refuse({ ...failure(e), code: 'blocked' });
      }
    }
    const first = dryRun ? undefined : this.#beforeRun(command);
    if (first) {
      entry ??= this.#enlist(
        command,
        this.#argsNow(command, given as CommandArgs, how.offered),
        options,
        how,
        'queued',
      );
      if (!(await waitTurn(first, entry.signal!))) return refuse(aborted);
    }
    // retired while it waited: nothing runs any more
    if (this.isRetired || signal?.aborted || entry?.signal!.aborted) return refuse(aborted);
    const ctx = this.#options.context.value;
    const prepared = this.#prepare(command, given, how.offered, ctx);
    if (!('args' in prepared)) return refuse(prepared);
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
    const refused = this.#laneRefusal(command, signal, how.frame);
    if (refused) return refuse({ ok: false, code: 'blocked', message: refused });
    if (entry) this.#queue.join(entry, prepared.args);
    else entry = this.#enlist(command, prepared.args, options, how);
    for (let runs = 1; ; runs++) {
      const outcome = await this.#execute(entry, prepared.args, options, how);
      if (!ahead?.again) return over(outcome);
      // (a host that never has enough would fill the page's memory)
      if (runs >= MaxRuns)
        return over(failure(new Error(`${titleOf(command)} was run ${runs} times and is not done.`)));
      entry = this.#enlist(command, prepared.args, options, how, 'loading');
      const { id } = entry;
      const more = ahead.again(entry.signal!, () => void this.cancel(id)).catch(() => undefined);
      const isStopped = !(await waitTurn(more, entry.signal!));
      // (stopped: what it did before is taken back first)
      const next = isStopped ? await atMost(more, StopMs) : await more;
      if (isStopped || !next) {
        this.#queue.remove(entry);
        return over(isStopped ? aborted : outcome);
      }
      options = { ...options, ...next };
      this.#queue.join(entry, prepared.args);
    }
  }

  /** Lists a run (§4.7), under a signal of its own that the caller's aborts; `before`: it joins the lane later. */
  #enlist(
    command: CommandDefinition<Ctx>,
    args: CommandArgs,
    { signal, quiet, gesture }: CommandRunOptions,
    { frame, pressed }: StartHow<Ctx>,
    before?: 'loading' | 'queued',
  ): RunEntry<Ctx> {
    const abort = new AbortController();
    const cancel = () => abort.abort();
    signal?.addEventListener('abort', cancel, { once: true });
    const paint = pressed && !frame ? this.#painted(command) : undefined;
    return this.#queue.add(
      {
        command,
        args,
        effect: effectOf(command),
        owner: this.#registry.ownerOf(command),
        signal: abort.signal,
        cancel,
        ...(frame ? { within: frame } : {}),
        ...(quiet || gesture !== undefined ? { quiet: true } : {}),
        ...(gesture !== undefined ? { gesture } : {}),
        ...(paint ? { paint } : {}),
        ...(signal ? { left: () => signal.removeEventListener('abort', cancel) } : {}),
      },
      before,
    );
  }

  /** The paint a pressed run waits for (§4.7): a `commit` or an `output` one's; what goes beside the lane needs the press. */
  #painted(command: CommandDefinition<Ctx>): Promise<void> | undefined {
    const effect = effectOf(command);
    return effect === 'commit' || effect === 'output' ? this.#options.painted?.() : undefined;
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
   * lane (§4.7); a lane command behind a busy lane is available (it queues). `undefined` for an unknown id. `given`: the
   * values the run would be given.
   */
  describe(
    id: string,
    given?: CommandArgs,
  ): { available: true } | { available: false; reason: string; detail?: CommandRefusal } | undefined {
    const command = this.get(id);
    if (!command) return undefined;
    const blocked = this.#refusal(command, given);
    if (blocked) {
      const { message, detail } = blocked;
      return { available: false, reason: message, ...(detail ? { detail: { message, ...detail } } : {}) };
    }
    const refused = this.#laneRefusal(command, undefined);
    return refused ? { available: false, reason: refused } : { available: true };
  }

  /** A run's arguments (commands §2.5), then what a form asks before its run (`when`, the formats, `check`); or why not. */
  #prepare(
    command: CommandDefinition<Ctx>,
    given: object,
    offered: CommandArgs | undefined,
    ctx: Ctx,
  ): { args: CommandArgs } | Failure {
    let args: Record<string, unknown>;
    try {
      const { takes, values, problem } = this.#startArgs(command, {
        ctx,
        offered: this.#offeredTo(command, offered),
        given,
      });
      const wrong = problem ?? missingArg(takes, values);
      if (wrong) return { ok: false, code: 'invalid', ...wrong };
      args = completeArgs(takes, values);
    } catch (e) {
      return failure(e);
    }
    const blocked = this.#refusal(command, args);
    if (blocked) return { ok: false, code: 'blocked', ...blocked };
    const unread = readFormats(command, this.#options.formats, args, ctx);
    if (unread) {
      const { field, refused } = unread;
      return {
        ok: false,
        code: refused.notFound ? 'not-found' : 'invalid',
        field,
        message: refused.message,
        ...(refused.hint ? { hint: refused.hint } : {}),
        ...(refused.code ? { detail: { code: refused.code } } : {}),
      };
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
        if (how.tell && !e.repeat) this.#refused(command, { code: 'blocked', message: reason });
        return false;
      }
    }
    if (!e.repeat && repeats) {
      this.#pressedKey = key;
      this.#pressedId = command.id;
    }
    const r = this.#open(command, { repeat: !!e.repeat });
    // A refusal is said at the press, not again at each repeat (one that loads first says its own).
    if (r.kind === 'blocked' && !e.repeat) this.#refused(command, { code: 'blocked', message: r.reason });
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

  /** The open invocation, while its run is in flight, queued or waiting before the queue. */
  #inFlight(): CommandInvocation<Ctx> | undefined {
    const active = this.#active.value;
    const status = active?.state.value.status;
    return status === 'running' || status === 'cancelling' ? active : undefined;
  }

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
    this.#dropPending((p) => gone.has(p.command));
    const active = this.#active.value;
    if (active && gone.has(active.command)) {
      active.close();
      this.#active.set(undefined);
    }
    const browsed = this.#browser.command;
    if (browsed && gone.has(browsed)) this.#browser.end();
  }

  /** A command that does not ask, picked (the menu, a key, a button): the person's run (commands §4.6, `origin`). */
  async #runNow(
    command: CommandDefinition<Ctx>,
    given: CommandArgs,
    { offered, entry, repeat }: PickHow<Ctx>,
  ): Promise<CommandResult | undefined> {
    const how = { remember: true, pressed: !repeat, ...(offered ? { offered } : {}), ...(entry ? { entry } : {}) };
    const r = await this.#start(command, given, { origin: 'person' }, how);
    return r.ok ? r.result : undefined;
  }

  /**
   * One run through the queue (§4.7): it waits for its turn in the lane (a queued run aborted leaves it, `aborted`),
   * runs, reports its outcome and leaves. `remember`: a person's pick, kept in the recents.
   */
  async #execute(
    entry: RunEntry<Ctx>,
    args: CommandArgs,
    options: CommandRunOptions,
    { remember, frame }: StartHow<Ctx>,
  ): Promise<RunOutcome> {
    const { signal: callerSignal, dryRun: _, ...given } = options;
    const { command } = entry;
    const signal = entry.signal!;
    // A person's run is told (commands §4.10); a group's never: the group has one outcome (§4.6, `group`).
    const told = isTold(options) && !frame;
    const report = (outcome: CommandOutcome<Ctx>) => {
      if (remember && outcome.kind === 'done') this.#remember(command);
      if (told) this.#report(entry, outcome);
    };
    try {
      if (entry.status === 'queued') {
        if (!(await waitTurn(entry.turn, signal))) {
          this.#queue.remove(entry);
          report({ kind: 'cancelled', command });
          return aborted;
        }
        // The runs ahead changed the context: `when` is asked again at its turn.
        const blocked = this.#refusal(command, args);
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
        signal,
        onProgress,
        ...(callerSignal ? { callerSignal } : {}),
      };
      const result = (await command.run(args, this.#options.context.value, signal, runOptions)) ?? {};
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
      if (signal.aborted) {
        report({ kind: 'cancelled', command });
        return aborted;
      }
      const failed = failure(e);
      frame?.broke(failed);
      report({ kind: 'failed', command, message: failed.message });
      return failed;
    }
  }

  /**
   * What a run waits for while a transaction is open (commands §4.8), before the lane; none otherwise. A `history` run
   * (Undo) cancels it first: its optimistic value goes and what it sent is put back with no step, then the run moves
   * through the steps before; one the lane refuses now cancels nothing (its caller asks the lane next). A command that
   * `awaitsEdits` (a save) waits for it to end.
   */
  #beforeRun(command: CommandDefinition<Ctx>): Promise<unknown> | undefined {
    if (this.transactions.pending.value === 0) return undefined;
    if (effectOf(command) === 'history')
      return this.#laneRefusal(command, undefined) ? undefined : this.transactions.cancelAll();
    return command.awaitsEdits ? this.transactions.idle() : undefined;
  }

  /** A run's progress, in `runs` (commands §4.6); a progress after it settled is dropped. */
  #progress(entry: RunEntry<Ctx> | undefined, p: { current: number; max: number; label?: string }): void {
    if (entry) this.#queue.progress(entry, { current: p.current, max: p.max, ...(p.label ? { label: p.label } : {}) });
  }

  /** A person's run refused before it started, told (commands §4.10); `shown`: where it was asked says it itself. */
  #refused(command: CommandDefinition<Ctx>, r: Pick<Failure, 'code' | 'message'>, shown?: boolean): void {
    const { code, message } = r;
    const open = shown ? { open: true } : {};
    this.#report(
      { command, owner: this.#registry.ownerOf(command) },
      code === 'aborted'
        ? { kind: 'cancelled', command }
        : code === 'blocked'
          ? { kind: 'blocked', command, message, ...open }
          : { kind: 'failed', command, message, code, ...open },
    );
  }

  /** An invocation settled: the run ends, its outcome is told, and it closes unless it stays to show an error. */
  #settled(invocation: CommandInvocation<Ctx>, outcome: CommandOutcome<Ctx>): void {
    const entry = this.#entryOf(invocation);
    if (entry) this.#queue.remove(entry);
    if (outcome.kind !== 'failed' && this.#active.value === invocation) {
      invocation.close();
      this.#active.set(undefined);
    }
    if (outcome.kind === 'done') this.#remember(outcome.command);
    this.#report(entry ?? { command: outcome.command, owner: this.#registry.ownerOf(outcome.command) }, outcome);
  }

  #report(run: Reporter<Ctx>, outcome: CommandOutcome<Ctx>): void {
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
    this.#dropPending();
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
