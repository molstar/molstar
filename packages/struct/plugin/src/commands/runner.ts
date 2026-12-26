/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The runner (plugin › Commands › Runner; plugin › History): what every Struct* run passes through between ui's
// manager and the command. A `commit` run is one engine transaction with a checkpoint, one history step (none when it
// says `changed: false`, EC-9), restored when it throws or aborts; a group is one checkpoint through the manager's
// `groupHooks`; runs inside a lane run or a group are part of its step. A `view`, `transient`, `read` or `output` run is
// checked against what it changed (`config.commands.checkEffects`). The run's origin is the read scope the asset
// policy judges by (`scope()`), and guards (the link check) refuse a run before it starts.

import type { State } from '@molstar/core/state';
import type { AssetManager } from '@molstar/core/util/assets';
import type { PluginContext } from '@molstar/engine/context';
import type { CommandGroupHooks, CommandRefusal, RunOutcome } from '@molstar/ui/commands/types';
import type { AheadOf, RunAhead } from '@molstar/ui/commands/manager';
import { firstMissed, type LoadEntry, type Loads, missed, type SceneNames, waitsFor } from './loads.js';
import { nodeWords, targetWords } from './target-words.js';
import type { TargetInput } from '../selection/types.js';
import { isWhereData } from '../selection/where-words.js';
import {
  type HistoryContext,
  DefaultHistoryLimits,
  HistoryModel,
  type HistoryOrigin,
  type StepOutcome,
} from '@molstar/ui/history/history-model';
import type { CoreConfig } from '../config.js';
import type { PendingWork, SettleSource } from '../engine/settle.js';
import type { EngineViews } from '../engine/views.js';
import { codeMessage } from '../reporting/codes.js';
import { codedError, isCodedError, type StructCode } from '../reporting/errors.js';
import type { LogAction, StructLog } from '../reporting/log.js';
import { structuresOf } from './structure-format.js';
import { structuresCalled } from '../selection/where.js';
import { structuresThatCame } from '../models/scene-current.js';
import type { StructSceneModel } from '../models/scene.js';
import type { KeptFiles } from '../security/kept-files.js';
import { redactText } from '../security/text.js';
import { cellFailed, markTransaction } from '../models/scene-edit.js';
import type { RunTasks } from '../models/tasks.js';
import { leftOut } from '../selection/numbers-read.js';
import type { StructTargetReader } from '../selection/reader.js';
import {
  boundCheckpoints,
  type Checkpoint,
  CheckpointBytesPerCell,
  CheckpointLevels,
  CheckpointMarks,
  type CheckpointPort,
  checkpointPort,
  type NotRestored,
  notRestoredWords,
  type Revision,
  revisionOf,
  sameRevision,
  type ViewHold,
} from './checkpoint.js';
import {
  NoStep,
  type PreparedRun,
  type RunScope,
  type Standing,
  type StructCommand,
  type StructCommandContext,
  type StructCommandReturn,
  type StructOrigin,
  type StructResult,
  type StructRunOptions,
} from './types.js';

/** How long a run that was stopped has to end, in ms, before it is given up; and while the plugin ends. */
const StopMs = 5000;
const EndMs = 1000;

/** Refuses a run before it starts (the security part's link check): a refusal fails it with its code. */
export type RunGuard = (command: StructCommand, options: StructRunOptions) => CommandRefusal | undefined;

/** A run the runner holds: its id (the log's and the events' run id), its command and the scope it reads in. */
export interface RunFrame {
  readonly run: number;
  readonly command: string;
  readonly scope: RunScope;
  /** A quiet run (`StructRunOptions.quiet`): no task, its occurrence marked. */
  readonly quiet?: true;
  /** Made in passing (`StructRunOptions.passing`), its occurrence marked. */
  readonly passing?: true;
  readonly pressed?: true;
  /** The run it is part of. */
  readonly within?: number;
  /** The lane's run or group it is in, at any depth. */
  readonly lane?: number;
  /** The title of the group a press made that it is in. */
  readonly group?: string;
  /** The last load asked for before it (`Loads.last`), as it was asked for. */
  readonly asked?: number;
}

/**
 * What hears the runs (the behavior registry, plugin › Behaviors › Events): each run's end and each history move as
 * occurrences (`held` when the run is a group's: delivered when it ends), and a group's bounds.
 */
export interface RunObserver {
  wants(kind: string): boolean;
  emit(kind: string, event: unknown, scope: RunScope | undefined, held?: boolean): void;
  groupBegin(): void;
  groupEnd(committed: boolean): void;
}

/** The scope of a change made now, and whether it is the open group's (held with its runs' occurrences). */
export interface Ambient {
  readonly scope: RunScope;
  readonly held: boolean;
}

export interface RunnerOptions {
  readonly engine: PluginContext;
  readonly config: CoreConfig;
  readonly log: StructLog;
  /** The canvas (`EngineViews`): what a run that needs it waits for while it is made; none: nothing waits. */
  readonly canvas?: Pick<EngineViews, 'status' | 'made'>;
}

/** The lane's top-level run or group: runs inside it are part of its step. */
interface Lane extends RunFrame {
  /** Its scope as it started: `scope` is narrower while an open reads as its file (`narrow`). */
  readonly own: RunScope;
  readonly context: HistoryContext;
}

/**
 * Who asked for a run, as the runner reads it (plugin › Commands › Runner): its scope's origin, else its own, else a
 * person's. A command reads its options' origin through this, never the raw option (a run with none is a person's).
 */
export function runOrigin(options: Pick<StructRunOptions, 'origin' | 'scope'> | undefined): StructOrigin {
  return options?.scope?.origin ?? options?.origin ?? 'person';
}

/** How much an origin may read: a file's or a link's least, a person's or the host's most. */
export function scopeRank(origin: StructOrigin): number {
  return origin === 'file' || origin === 'link' ? 0 : origin === 'url' ? 1 : 2;
}

const depthOf = (scope: RunScope) => (typeof scope.depth === 'number' ? scope.depth : 0);

/** Whether `a` may do less than `b`: a lower rank; on a tie, deeper in a chain of behaviors (plugin › Behaviors › Origin). */
export function narrower(a: RunScope, b: RunScope): boolean {
  const ra = scopeRank(a.origin);
  const rb = scopeRank(b.origin);
  return ra < rb || (ra === rb && depthOf(a) > depthOf(b));
}

/**
 * The scope of a run that asked for `asked` inside `standing` (plugin › Commands › Runner, An inner run): what it asked
 * for where that is no more than `standing`, else `standing`; a link's stays the link's. Of the hosts a person allowed,
 * inside a scope that reads less than a person's only those `standing` has too.
 */
export function innerScope(asked: RunScope | undefined, standing: RunScope): RunScope {
  if (!asked || asked === standing || standing.origin === 'link') return standing;
  const [a, s] = [scopeRank(asked.origin), scopeRank(standing.origin)];
  const { origin, allowedHosts, ...rest } = asked;
  // nothing asked beside the origin it stands in: the same object, by which a group knows its runs
  if (a > s || (origin === standing.origin && !allowedHosts && !Object.keys(rest).length)) return standing;
  const kept = standing.allowedHosts;
  const hosts =
    s < scopeRank('person') && allowedHosts instanceof Set
      ? new Set([...allowedHosts].filter((h) => kept instanceof Set && kept.has(h)))
      : allowedHosts;
  const depth = Math.max(depthOf(asked), depthOf(standing));
  return { origin, ...rest, ...(hosts !== undefined ? { allowedHosts: hosts } : {}), ...(depth ? { depth } : {}) };
}

/** What made a run (plugin › Commands › Runner, Who is told), as its occurrence and its task say it. */
export const madeBy = (frame: RunFrame): { readonly by?: 'press' | 'behavior' } =>
  frame.pressed ? { by: 'press' } : depthOf(frame.scope) ? { by: 'behavior' } : {};

/**
 * What a run's or a group's options ask for: a scope, else an origin's own (an origin alone is its scope too). A link's
 * is a link's, whatever scope it is given.
 */
const asks = ({ origin, scope }: Pick<StructRunOptions, 'origin' | 'scope'>): RunScope | undefined => {
  if (scope && (origin !== 'link' || scope.origin === 'link')) return scope;
  return origin === undefined ? undefined : { ...scope, origin };
};

type RunnerStart = Pick<
  StructRunOptions,
  'origin' | 'scope' | 'signal' | 'callerSignal' | 'pressed' | 'within' | typeof NoStep
>;

export class CommandRunner {
  readonly history: HistoryModel<Checkpoint>;
  /** History's checkpoint port: what a `restores` run is put back with. */
  #port!: CheckpointPort;
  readonly levels = new CheckpointLevels();
  /** Documents a part goes back to in a run (plugin › History › Checkpoint, Marks). */
  readonly marks: CheckpointMarks;
  readonly #options: RunnerOptions;
  #guards: RunGuard[] = [];
  #finish: ((signal: AbortSignal) => Promise<void>)[] = [];
  #serial = 0;
  #lane: Lane | undefined;
  /** Lane runs started and document moves begun or ended, ever: a check beside the lane reads whether one was meanwhile. */
  #laneEpoch = 0;
  /** Runs beside the lane that change the document under way (an undo, a snapshot step, a restore). */
  #moving = 0;
  /** The runs in flight, each with what stops it (the plugin's `dispose`) and its end. */
  readonly #inFlight = new Map<
    number,
    { readonly frame: RunFrame; readonly args: object; readonly stop: AbortController; done: Promise<unknown> }
  >();
  #gesture:
    | {
        readonly id: string;
        readonly key: string;
        readonly end: (discard?: boolean) => void;
        readonly origin: HistoryOrigin;
        changed: boolean;
        /** Its latest run once more, as no step: what it set is in the gesture's already. */
        again?: () => Promise<unknown>;
      }
    | undefined;
  /** Aborts the open group's finish work when the runner stops (plugin › Lifecycle): a stop does not wait on it. */
  #groupAbort: AbortController | undefined;
  #group: { readonly finish: (failed: boolean) => void; readonly done: Promise<unknown> } | undefined;
  /** The open group's scope: its runs carry it (`@molstar/ui`'s group scope), what marks them as its. */
  #groupScope: RunScope | undefined;
  /** A lane run or group from its start until its step is recorded or restored. */
  #laneOpen = false;
  /** The title of the lane's latest run, or its group's label: what a restore after its failure takes back. */
  #laneTitle = '';
  #idle: (() => void)[] = [];
  #saidDropped = false;
  #unbound: { unsubscribe(): void } | undefined;
  #disposed = false;
  /** What ends the engine's reads: the runs that write it now (a run, those it composes, a group's), and the stop. */
  readonly #reading = new Set<AbortSignal>();
  readonly #stopped = new AbortController();
  /** The view before each step that is open (a run, a group, a gesture). */
  readonly #holds = new Set<readonly ViewHold[]>();
  /** What the group just taken back could not bring back: its answer says it. */
  #groupLost: readonly NotRestored[] = [];
  /** What hears the runs: set once by the plugin. */
  observer: RunObserver | undefined;
  /** What lists the runs as tasks (plugin › Reporting › Tasks): set once by the plugin. */
  tasks: RunTasks | undefined;
  /** The target reader: what a run's targets left out (plugin › Commands › Runner). */
  targets: StructTargetReader | undefined;
  /** The open group's run id: its runs are its tasks' children. */
  #groupRun: number | undefined;

  constructor(options: RunnerOptions) {
    this.#options = options;
    const { config, engine, log } = options;
    const slow = (ms: number, step?: string) => {
      if (ms <= config.history.applyBudgetMs) return;
      const label = step ?? this.#laneTitle;
      const code = 'struct.history.slow-step';
      log.report({ code, severity: 'info', message: codeMessage(code, { label, ms: Math.round(ms) }) });
    };
    const port = (this.#port = checkpointPort(engine, this.levels, slow, () => this.#files));
    this.marks = new CheckpointMarks(port, () => this.#lane !== undefined);
    const { limit } = config.history;
    // as many steps as asked for, and as many to redo (the bytes bound what they hold); none: no undo
    const kept = limit && Math.max(limit, DefaultHistoryLimits.capacity);
    this.history = new HistoryModel<Checkpoint>(port, {
      capacity: kept,
      maxRedo: kept,
      checkpoints: limit,
      // Undo stays on whatever a checkpoint costs; only one over every byte allowed is not kept (EC-132).
      budget: { ms: Number.POSITIVE_INFINITY, bytes: Number.POSITIVE_INFINITY },
      hardLimit: { ms: Number.POSITIVE_INFINITY, bytes: config.history.maxCheckpointBytes },
    });
    this.#bound();
    // a page's turn in a run that asks much of the atoms (plugin › Commands › Runner, A stop): it says how far it is,
    // and ends there once it is stopped
    const { queryWork } = engine;
    this.#stopsQueries = queryWork.stopsBy(() => this.signals());
    queryWork.told = (p) => {
      const run = this.#building ?? this.#lane?.run;
      if (run !== undefined) this.tasks?.progress(run, { ...p, label: 'Building' });
    };
  }
  readonly #stopsQueries: () => void;
  /** The task of the load that is being built. */
  #building: number | undefined;

  /** What `work` gave, unless it ended for its stop with a part of its queries not asked: that is taken back. */
  async #whole<T>(work: Promise<T>, signal: AbortSignal): Promise<T> {
    const value = await work;
    if (signal.aborted && this.#options.engine.queryWork.isGivenUp) throw signal.reason;
    return value;
  }

  /** The manager's `groupHooks`: a group is one checkpoint and one step (plugin › History, Groups). */
  readonly groupHooks: CommandGroupHooks = {
    // a disposed plugin opens no group, as it starts no run (plugin › Lifecycle): no checkpoint, no transaction
    begin: (label, options) =>
      this.#disposed
        ? Promise.reject(codedError('struct.plugin.disposed', codeMessage('struct.plugin.disposed')))
        : new Promise<void>((started, failed) => {
            let finish!: (failed: boolean) => void;
            const finished = new Promise<boolean>((r) => {
              finish = r;
            });
            const pressed = this.#pressedGroups.get((options?.scope ?? {}) as RunScope);
            const run = pressed ?? ++this.#serial;
            const abort = (this.#groupAbort = new AbortController());
            // the group's own scope (else its origin, else who asked: a person): its inner runs and engine reads judged so
            const scope = (options?.scope as RunScope | undefined) ?? {
              origin: runOrigin(options as StructRunOptions),
            };
            this.#groupScope = scope;
            this.#groupRun = run;
            const frame = {
              run,
              command: 'group',
              scope,
              ...(pressed !== undefined ? { pressed: true as const } : {}),
            };
            this.tasks?.begin(frame, label, undefined, true, 'group');
            this.observer?.groupBegin();
            const view = this.#holdView();
            const by = { kind: 'group', ...(pressed !== undefined ? { pressed: true as const } : {}) };
            const isApart = this.#unrecorded.has(scope);
            const work = (context: HistoryContext) =>
              this.#transaction(async () => {
                this.#laneTitle = label;
                this.#enterLane({ run, command: 'group', scope, own: scope, context });
                started();
                const failed = await finished;
                if (!failed) await this.#finishLane(abort.signal);
                return { failed };
              });
            const isFailed = (v: { readonly failed: boolean }) => v.failed;
            const done = (
              isApart
                ? this.#aside((origin) =>
                    this.history.run(label, origin ?? by, this.#apart(work, isFailed), {
                      changed: false,
                      failed: isFailed,
                    }),
                  )
                : this.history.group(label, by, work, { failed: isFailed })
            ).then(
              (o) => {
                if (o.failed) this.#groupLost = this.#sayNotRestored(label);
                view(!o.failed, !isApart);
                if (this.#groupAbort === abort) this.#groupAbort = undefined;
                this.#leaveLane(run);
                this.#groupEnd(!o.failed, scope, o.step);
                return o;
              },
              (e) => {
                this.#groupLost = this.#sayNotRestored(label);
                view(false);
                if (this.#groupAbort === abort) this.#groupAbort = undefined;
                this.#leaveLane(run);
                this.#groupEnd(false, scope);
                throw e;
              },
            );
            done.catch(failed);
            this.#group = { finish, done };
          }),
    commit: () => this.#endGroup(false),
    rollback: () => this.#endGroup(true),
  };

  /**
   * The assets a run reads through, bound to its own scope (plugin › Commands › Runner): a run's `ctx.assets`. The
   * returned function removes it.
   */
  scopeAssets(provider: (scope: RunScope) => AssetManager): () => void {
    this.#scopedAssets = provider;
    return () => {
      if (this.#scopedAssets === provider) this.#scopedAssets = undefined;
    };
  }

  /** The files a checkpoint keeps and a restore reads (plugin › History, Files of a step). Removed by what it returns. */
  keepFiles(files: KeptFiles): () => void {
    this.#files = files;
    return () => {
      if (this.#files === files) this.#files = undefined;
    };
  }

  #files: KeptFiles | undefined;
  #scopedAssets: ((scope: RunScope) => AssetManager) | undefined;
  /** Each run by the signal its command was given: a run made with it is that run's (its origin travels with it). */
  readonly #bySignal = new WeakMap<AbortSignal, RunFrame>();
  /** Each run by the manager's own signal of it (`options.signal`), what a group joins it by. */
  readonly #byOuter = new WeakMap<AbortSignal, RunFrame>();

  /** The scopes of the open group's runs that are not the group's own. */
  #ofGroup = new WeakSet<RunScope>();

  /** The groups' standings by the signal their runs take: a run given it (`commands.run`) is the group's too. */
  readonly #bands = new WeakMap<AbortSignal, Standing>();

  /** What a run or a group given this signal is part of: the run or the group whose signal it is. */
  #standingOf(signal: AbortSignal | undefined): Standing | undefined {
    if (!signal) return undefined;
    const frame = this.#bySignal.get(signal) ?? this.#byOuter.get(signal);
    if (!frame) return this.#bands.get(signal);
    const { scope, run, lane, group, pressed } = frame;
    return {
      scope,
      run,
      ...(lane !== undefined ? { lane } : {}),
      ...(group !== undefined ? { group } : {}),
      ...(pressed ? { pressed } : {}),
    };
  }

  /**
   * What a run or a group with these options may do and who hears of it (plugin › Commands › Runner, An inner run): the
   * one place that says it, for a run, a group's, a joined group's and one given another's signal.
   */
  stands(options: RunnerStart): Standing {
    const { within } = options;
    const by = this.#standingOf(options.callerSignal ?? options.signal);
    const lane = this.#lane;
    let scope = asks(options);
    let inLane: number | undefined;
    for (const outer of [within, by]) {
      if (!outer) continue;
      const of = lane && (lane.run === outer.run || lane.run === outer.lane || this.#isOfGroup(outer.scope));
      if (of) inLane = lane.run;
      // what is in the lane is narrower while an open there reads as its file
      const now = of && lane.scope !== lane.own ? innerScope(outer.scope, lane.scope) : outer.scope;
      const inner = innerScope(scope, now);
      if (inner !== outer.scope && this.#isOfGroup(outer.scope)) this.#ofGroup.add(inner);
      scope = inner;
    }
    const outer = by ?? within;
    const pressed = options.pressed ?? (outer ? !!outer.pressed : options.origin === 'person');
    return {
      scope: scope ?? { origin: 'person' },
      ...(outer?.run !== undefined ? { run: outer.run } : {}),
      ...(inLane !== undefined ? { lane: inLane } : {}),
      ...(outer?.group !== undefined ? { group: outer.group } : {}),
      ...(pressed ? { pressed: true } : {}),
    };
  }

  /**
   * `stands`, and the options as all that comes after reads them (the guards, the command, its `before`, its dry run):
   * a raw one, which may ask for more than it has, goes no further. `origin` is a person's by name for a press only, as
   * what is handed on in it says who is told.
   */
  #settled(options: StructRunOptions): { readonly standing: Standing; readonly options: StructRunOptions } {
    const standing = this.stands(options);
    const { scope, pressed } = standing;
    const origin = scope.origin === 'person' && !pressed ? undefined : scope.origin;
    return { standing, options: { ...options, origin, scope, pressed: !!pressed } };
  }

  /** `stands` for a group: a scope of its own, by which the runner knows its runs, unless it joins the lane's. */
  groupStands(options: RunnerStart, label: string): Standing {
    const s = this.stands(options);
    const own = this.#lane?.own === s.scope || this.#isOfGroup(s.scope) ? s : { ...s, scope: { ...s.scope } };
    if (own !== s && options[NoStep]) this.#unrecorded.add(own.scope);
    // one a press made is told once, by its title: its runs are part of it
    if (!own.pressed || own.run !== undefined) return own;
    const run = ++this.#serial;
    this.#pressedGroups.set(own.scope, run);
    return { ...own, run, group: label };
  }

  /** Whether a group is a press's own, not one a run made: ui tells its end (`commands.outcomes`). */
  isTold(group: Standing): boolean {
    return this.#pressedGroups.has(group.scope) && this.#pressedGroups.get(group.scope) === group.run;
  }
  /** The groups that are no step (`unrecorded`), by their scope. */
  readonly #unrecorded = new WeakSet<RunScope>();
  /** The groups a press made, each by its scope with its run id. */
  readonly #pressedGroups = new WeakMap<RunScope, number>();

  /** A run's signal as ui knows it: the one a command got as its argument is the runner's own. */
  outer(signal: AbortSignal | undefined): AbortSignal | undefined {
    return (signal && this.#outer.get(signal)) ?? signal;
  }
  readonly #outer = new WeakMap<AbortSignal, AbortSignal>();

  /** A group's runs take `signal`: one given it alone is the group's. A joined group's is its outer's. */
  bindGroup(signal: AbortSignal, standing: Standing) {
    if (!this.#bands.has(signal)) this.#bands.set(signal, standing);
  }

  #isOfGroup(scope: RunScope): boolean {
    return !!this.#groupScope && (scope === this.#groupScope || this.#ofGroup.has(scope));
  }

  /** The gesture open now, or the group: the same object until it ends. What a gesture's runs keep from its start. */
  get turn(): object | undefined {
    return this.#gesture ?? this.#groupScope;
  }

  /**
   * ui's `endGesture` (plugin › History): the open gesture's step ends now, told `committed` once, instead of at the
   * next other run; `discard`: its runs were put back (a cancelled drag), no step.
   */
  endGesture(gesture: string, options: { readonly discard: boolean }): void {
    const open = this.#gesture;
    if (!open || !open.key.startsWith(`${gesture}|`)) return;
    this.#gesture = undefined;
    open.end(options.discard);
  }

  /** The view held before a step; the returned function ends that: `kept`, or given back (plugin › History). */
  #holdView(): (kept: boolean, isStep?: boolean) => void {
    const held = this.levels.list.flatMap((l) => l.hold?.() ?? []);
    this.#holds.add(held);
    return (kept, isStep = true) => {
      if (!this.#holds.delete(held)) return;
      for (const back of held) {
        if (kept) back.drop?.(isStep);
        else back();
      }
    };
  }

  /**
   * `run`, a view run of the open step's own (a script's `select`): what it leaves of the view is the step's to give
   * back. One that finds somebody else's change leaves it theirs.
   */
  async ofStep<R>(effect: string | undefined, run: () => Promise<R>): Promise<R> {
    if (effect !== 'view') return run();
    const own = [...this.#holds].flatMap((held) => held.filter((h) => h.isOwn?.()));
    try {
      return await run();
    } finally {
      for (const h of own) h.keep?.();
    }
  }

  /** Work every lane run does after its own, in its transaction and step (`StructFeatureContext.runs.finish`). */
  addFinish(work: (signal: AbortSignal) => Promise<void>): () => void {
    this.#finish = [...this.#finish, work];
    return () => {
      this.#finish = this.#finish.filter((w) => w !== work);
    };
  }

  async #finishLane(signal: AbortSignal) {
    for (const work of this.#finish) await work(signal);
  }

  /** A guard every run passes first; the returned function removes it. */
  addGuard(guard: RunGuard): () => void {
    this.#guards = [...this.#guards, guard];
    return () => {
      this.#guards = this.#guards.filter((g) => g !== guard);
    };
  }

  /**
   * Runs `work` with the lane's reads judged in `scope` (an open's: its file's), then the lane's own again. It narrows
   * only: a scope that would read more than the lane's (`file`, `link` < `url` < `person`, `host`, `script`) is refused
   * (`struct.command.scope-widened`). Outside a lane run there is nothing to narrow: refused the same.
   */
  async narrow<T>(scope: RunScope, work: () => Promise<T>): Promise<T> {
    const lane = this.#lane;
    if (!lane || scopeRank(scope.origin) > scopeRank(lane.scope.origin)) {
      const code = 'struct.command.scope-widened';
      throw codedError(code, codeMessage(code, { from: lane?.scope.origin ?? 'none', to: scope.origin }));
    }
    this.#lane = { ...lane, scope };
    try {
      return await work();
    } finally {
      if (this.#lane?.run === lane.run) this.#lane = lane;
    }
  }

  #calling = false;

  /**
   * `fn` called as a function of the open run (an added word's): until its first `await` a lane run of the page's own
   * plugin is known to be its, and would wait for the run it is in (plugin › Commands › Runner, A function's call).
   */
  readonly calls = <T>(fn: () => T): T => this.#during(true, fn);

  /** `fn` run for the plugin itself, whatever function is being called. */
  readonly notCalled = <T>(fn: () => T): T => this.#during(false, fn);

  /** Whether such a function is being called now. */
  get calling(): boolean {
    return this.#calling;
  }

  #during<T>(calling: boolean, fn: () => T): T {
    const outer = this.#calling;
    this.#calling = calling;
    try {
      return fn();
    } finally {
      this.#calling = outer;
    }
  }

  /** Drops the redo list (a change the redo steps were not taken against). */
  dropRedo() {
    const keep = this.history.limits.maxRedo;
    this.history.setLimits({ maxRedo: 0 });
    this.history.setLimits({ maxRedo: keep });
  }

  /** The scope reads are judged in now: the lane run's (a load's origin), else none (plugin › Commands › Runner). */
  scope(): RunScope | undefined {
    return this.#lane?.scope;
  }

  /**
   * What ends a read the engine makes now (plugin › Commands › Runner): the stop of the run that writes it, of those it
   * composes (one stopped stops the whole), and the plugin's; `bound`, the plugin's alone. A rollback runs after its
   * run: only the plugin's ends its reads.
   */
  signals(bound = false): readonly AbortSignal[] {
    return bound ? [this.#stopped.signal] : [...this.#reading, this.#stopped.signal];
  }

  /** `work`, the engine's reads meanwhile ended by `signal`. */
  async #reads<T>(signal: AbortSignal, work: () => Promise<T>): Promise<T> {
    const own = !this.#reading.has(signal);
    this.#reading.add(signal);
    try {
      return await work();
    } finally {
      if (own) this.#reading.delete(signal);
    }
  }

  /**
   * `work`; stopped, it has `StopMs` to end (`EndMs` once the plugin ends), then it is given up: the run fails as
   * stopped, what it did is taken back, and nobody waits for it.
   */
  async #ends<T>(work: Promise<T>, signal: AbortSignal): Promise<T> {
    const plugin = this.#stopped.signal;
    let timer: ReturnType<typeof setTimeout> | undefined;
    let stop!: () => void;
    const late = new Promise<never>((_, reject) => {
      stop = () => {
        clearTimeout(timer);
        timer = setTimeout(() => reject(signal.reason), plugin.aborted ? EndMs : StopMs);
      };
    });
    if (signal.aborted) stop();
    signal.addEventListener('abort', stop, { once: true });
    plugin.addEventListener('abort', stop, { once: true });
    try {
      return await Promise.race([this.#whole(work, signal), late]);
    } finally {
      clearTimeout(timer);
      signal.removeEventListener('abort', stop);
      plugin.removeEventListener('abort', stop);
    }
  }

  /** What the latest restore could not bring back, reported (plugin › History › Reads of a restore). */
  #sayNotRestored(source: string): readonly NotRestored[] {
    const lost = this.#port.takeNotRestored();
    if (!lost.length || this.#disposed) return [];
    const code = 'struct.history.not-restored';
    this.#options.log.report({
      code,
      severity: 'warning',
      message: codeMessage(code, { what: notRestoredWords(lost) }),
      source,
    });
    return lost;
  }

  /** What a failed run throws: beside its own error, what its rollback could not bring back. */
  #takenBack(e: unknown, source: string): unknown {
    const lost = this.#sayNotRestored(source);
    if (!lost.length) return e;
    const own = isCodedError(e) ? e : undefined;
    const { message, data } = withLost(e instanceof Error ? e.message : String(e), own?.data, lost);
    return codedError(own?.code ?? 'struct.history.not-restored', message, own?.detail, e, data);
  }

  /** A group's answer: beside its own error, what its rollback could not bring back. */
  async grouped<R>(outcome: Promise<RunOutcome<R>>): Promise<RunOutcome<R>> {
    const r = await outcome;
    const lost = this.#groupLost;
    this.#groupLost = [];
    if (r.ok || !lost.length) return r;
    const { message, data } = withLost(r.message, r.detail?.data, lost);
    return { ...r, message, detail: { code: r.detail?.code ?? 'struct.history.not-restored', ...r.detail, data } };
  }

  /**
   * The scope of a change made now (plugin › Behaviors › Origin): the narrowest of the lane run's (narrowed: an open's
   * file) and every run in flight, a tie the deepest; none outside any run. Held when it is the open group's.
   */
  ambient(): Ambient | undefined {
    let out = this.#lane?.scope;
    for (const { frame } of this.#inFlight.values()) if (!out || narrower(frame.scope, out)) out = frame.scope;
    if (!out) return undefined;
    const group = this.#groupScope;
    return { scope: out, held: !!group && (out === group || out === this.#lane?.scope) };
  }

  /** Resolves once no lane run or group is open: its transaction applied and its step recorded or restored. */
  idle(): Promise<void> {
    return this.#laneOpen ? new Promise((r) => this.#idle.push(r)) : Promise.resolve();
  }

  #laneDone() {
    this.#laneOpen = false;
    for (const r of this.#idle.splice(0)) r();
  }

  /** The run reports belong to now: the lane's. */
  current(): RunFrame | undefined {
    return this.#lane;
  }

  /** The runs in flight, as settle's source (`command`). */
  readonly settleSource: SettleSource = {
    collect: (out: PendingWork[]) => {
      for (const f of this.#inFlight.values()) out.push({ kind: 'command', label: f.frame.command });
    },
  };

  revision(): Revision {
    return revisionOf(this.#options.engine, this.levels);
  }

  /**
   * Whether `def` waits for the canvas being made now (plugin › Commands › Runner, The canvas's making): its `when`
   * refuses for want of a view alone, or it does otherwise with one (`usesCanvas`).
   */
  awaitsCanvas(def: StructCommand, args: object, ctx: StructCommandContext): boolean {
    if (this.#options.canvas?.status.value.status !== 'making') return false;
    if (def.usesCanvas?.(args)) return true;
    const can = def.when?.(ctx, args as never);
    return typeof can === 'object' && can.code === 'struct.view.none';
  }

  /** Waits for the canvas being made, then asks again what could not be asked before it; throws the refusal. */
  async canvasMade(def: StructCommand, args: object, ctx: StructCommandContext, signal: AbortSignal): Promise<void> {
    await this.#options.canvas?.made(signal);
    const can = def.when?.(ctx, args as never) ?? true;
    const refusal = can === true ? def.check?.(args as never, ctx) : can;
    if (refusal === undefined) return;
    if (typeof refusal === 'string') throw new Error(refusal);
    throw codedError(refusal.code, refusal.message, undefined, undefined, refusal.data);
  }

  /** `def.run` as ui's run: guards, the effect's path, the log of a failure. */
  wrap(
    def: StructCommand,
  ): (
    args: object,
    ctx: StructCommandContext,
    signal: AbortSignal,
    options?: StructRunOptions,
  ) => Promise<StructCommandReturn<unknown>> {
    return (args, ctx, callerSignal, options = {}) => {
      if (this.#disposed) {
        return Promise.reject(codedError('struct.plugin.disposed', codeMessage('struct.plugin.disposed')));
      }
      const run = ++this.#serial;
      // One made inside another (that run's signal, a group's) has no more than it; else its own scope, never the
      // lane's: a run beside the lane reads as who asked for it.
      const settled = this.#settled(options);
      options = settled.options;
      const { scope, run: within, lane, group, pressed } = settled.standing;
      const frame: RunFrame = {
        run,
        command: def.id,
        scope,
        ...(options.quiet ? { quiet: true as const } : {}),
        ...(options.passing ? { passing: true as const } : {}),
        ...(pressed ? { pressed } : {}),
        ...(within !== undefined ? { within } : {}),
        ...(lane !== undefined ? { lane } : {}),
        ...(group !== undefined ? { group } : {}),
        ...(options.asked !== undefined ? { asked: options.asked } : {}),
      };
      // its task (plugin › Reporting › Tasks): a child of the run it is part of, or of the open group it runs in; a
      // quiet run is none
      const tasks = options.quiet ? undefined : this.tasks;
      if (tasks) {
        const parent = within ?? (this.#isOfGroup(scope) ? this.#groupRun : options.aheadRun);
        tasks.begin(frame, def.title, parent, def.cancellable !== false, def.id, options.holds ?? def.holds ?? false);
        const caller = options.onProgress;
        options = {
          ...options,
          onProgress: (p) => {
            tasks.progress(run, p);
            caller?.(p);
          },
        };
      }
      const stop = new AbortController();
      const signal = AbortSignal.any([callerSignal, stop.signal]);
      const stopping = () => tasks?.stopping(run);
      if (tasks) signal.addEventListener('abort', stopping, { once: true });
      this.#bySignal.set(signal, frame);
      this.#byOuter.set(callerSignal, frame);
      this.#outer.set(signal, callerSignal);
      // In flight before it starts: a run that ends at once (a guard's refusal) takes itself out in its `finally`.
      const entry = { frame, args, stop, done: Promise.resolve() as Promise<unknown> };
      this.#inFlight.set(run, entry);
      const done = this.#run(def, args, ctx, signal, options, frame);
      entry.done = done.catch(() => undefined);
      // Node.js keeps a combined signal, and all its listeners reach, as long as it has one
      if (tasks) void entry.done.then(() => signal.removeEventListener('abort', stopping));
      return done;
    };
  }

  /** The loads on their way (plugin › Loading › A load under way): set once by the plugin. */
  loads!: Loads;
  /** Each load's by its task, until it is over. */
  readonly #landing = new Map<number, LoadEntry>();
  /**
   * The last load asked for before a scene was replaced (`replacesScene`), by the run or group it is part of: once that
   * is done, and not taken back, those up to it are stopped.
   */
  readonly #replacing = new Map<number, number>();

  /** The outermost run or group of a run. */
  #rootOf(frame: RunFrame): RunFrame {
    let root = frame;
    for (let up: RunFrame | undefined = frame; up; ) {
      root = up;
      up = up.within === undefined ? undefined : this.#inFlight.get(up.within)?.frame;
    }
    return root;
  }

  #sceneReplaced(root: number, isDone: boolean) {
    const asked = this.#replacing.get(root);
    if (asked === undefined) return;
    this.#replacing.delete(root);
    if (isDone) this.loads.replaced(asked);
  }

  /** The scene is about to be replaced as a whole by the lane run (`runs.replacing`). */
  replacing(): Promise<void> {
    return this.#port.replacing();
  }

  /**
   * A step of the story shown by `work`, its reads ended by `signal`: given up then, the document is as it was before
   * (`runs.showing`).
   */
  async showing(signal: AbortSignal, work: () => Promise<void>): Promise<void> {
    const { isHolding } = this.#port;
    const before = this.#port.checkpoint();
    try {
      await this.#reads(signal, work);
    } catch (e) {
      if (signal.aborted) await this.#port.restore(before);
      throw e;
    } finally {
      if (!isHolding) this.#port.idle();
    }
  }

  /** As another scene is about to be shown by no run (a story that plays on); what it gives is called once it is. */
  replaces(): () => void {
    const asked = this.loads.last;
    return () => this.loads.replaced(asked);
  }

  /** Whether a run would stand alone: none is in flight, `isFree` that ui lists none either. */
  unchanged(def: StructCommand, args: object, ctx: StructCommandContext, options: StructRunOptions) {
    if (this.#laneOpen || this.#inFlight.size || !this.#mayStart(def, args, ctx, options)) return undefined;
    return def.unchanged?.(args as never, this.#settled(options).options);
  }

  /** Whether a run goes before the lane at all: not one that has it (a group's, given another run's signal), nor one refused now. */
  #mayStart(def: StructCommand, args: object, ctx: StructCommandContext, options: StructRunOptions): boolean {
    const given = options.signal;
    if (this.#disposed || options.dryRun || given?.aborted || (given && this.#bySignal.has(given))) return false;
    const { options: standing } = this.#settled(options);
    return (
      !this.#guards.some((guard) => guard(def, standing)) &&
      (def.when?.(ctx, args as never) ?? true) === true &&
      !def.check?.(args as never, ctx)
    );
  }

  /**
   * What comes before a run waits for the lane (plugin › Commands › Runner, Before the lane), as ui's `ahead`: what its
   * command reads (`before`), the loads asked for before it (a load's own order, an edit of what they bring).
   */
  ahead(def: StructCommand, run: RunAhead<StructCommandContext>, ctx: StructCommandContext): AheadOf | undefined {
    const options = run.options as StructRunOptions;
    if (!def.before && !def.loads && !def.replacesScene && !this.loads.isAny) return undefined;
    const given = options.signal;
    if (this.#disposed || (given && this.#bySignal.has(given))) return undefined;
    const settled = this.#settled(options);
    const { scope, pressed } = settled.standing;
    const standing = settled.options;
    const who = { pressed: !!pressed, isBehavior: depthOf(scope) > 0, origin: scope.origin };
    const scene = (ctx.models as { scene?: StructSceneModel }).scene;
    const { loads: waits, byName } = waitsFor({ def, given: run.given, ...who }, this.loads.pending, this.#names(ctx));
    if (def.replacesScene && !def.loads && !waits.length) {
      const asked = this.loads.last;
      return { start: () => Promise.resolve({ asked }), ended: () => {} };
    }
    if (!def.before && !def.loads && !waits.length) return undefined;
    let args = run.prepare() as object | undefined;
    let may = !!args && this.#mayStart(def, args, ctx, options);
    const label = may || waits.length ? def.loads?.((args ?? run.given) as never, standing) : undefined;
    if (!waits.length && !(may && (def.before || label !== undefined))) return undefined;
    // (one that shows another scene stops them)
    const isReplaced = !!def.replacesScene?.((args ?? run.given) as never);
    const earlier = label === undefined || isReplaced ? [] : [...this.loads.pending];
    const load = label === undefined ? undefined : this.loads.add(def, run.given, label, standing, who.pressed);
    // one task from the press to its end, the lane run its part: one sign, one Cancel
    const tasks = options.quiet ? undefined : this.tasks;
    const task = ++this.#serial;
    const frame: RunFrame = { run: task, command: def.id, scope, ...(pressed ? { pressed } : {}) };
    if (load) this.#landing.set(task, load);
    let stopNow = () => {};
    /** Its listeners, taken off with its end (a stop in the lane is heard by them too): a signal with one is kept. */
    const unheard: (() => void)[] = [];
    /**
     * `work` in flight, as a run is: it can be stopped, and what waits for the runs waits for it, until it is stopped
     * (`isUndone`: until it took back what it did, or the plugin ends).
     */
    const inFlight = async <T>(
      signal: AbortSignal,
      work: (signal: AbortSignal) => Promise<T>,
      isUndone = false,
    ): Promise<T> => {
      const stop = new AbortController();
      const own = AbortSignal.any([signal, stop.signal]);
      const stopping = () => {
        load?.set('stopping');
        tasks?.stopping(task);
      };
      own.addEventListener('abort', stopping, { once: true });
      unheard.push(() => own.removeEventListener('abort', stopping));
      const done = orStopped(work(own), isUndone ? this.#stopped.signal : own);
      this.#inFlight.set(task, { frame, args: args ?? run.given, stop, done: done.catch(() => {}) });
      try {
        return await done;
      } finally {
        this.#inFlight.delete(task);
      }
    };
    let prepared: PreparedRun | undefined;
    /** One whose `again` failed: asked no more, let go of with the run. */
    let spent: PreparedRun | undefined;
    const before = async (signal: AbortSignal) => {
      if (!def.before || !may) return;
      try {
        const own = this.#scoped(ctx, scope);
        const reads =
          own.assets && tasks ? { ...own, assets: listedReads(own.assets, (id) => tasks.own(id, task)) } : own;
        const made = await def.before(args as never, reads, signal, standing);
        prepared = made;
        // stopped while it was made: nobody else lets go of it
        if (isOver) made?.dispose(false);
      } catch (e) {
        prepared = new FailedBefore(e);
      }
    };
    let isOver = false;
    const start = async (signal: AbortSignal) => {
      const isAny = byName || !who.pressed || !scene || !structuresThatCame(scene).length;
      const lost = isAny ? await firstMissed(waits, (over) => orStopped(over, signal)) : undefined;
      if (lost) throw missed(lost, def.nothing);
      if (waits.length) {
        // what it acts on is there now: read of it, not of the scene before
        args = run.prepare() as object | undefined;
        may = !!args && this.#mayStart(def, args, ctx, options);
      }
      await before(signal);
      // a load that failed holds nobody's place: its failure is told now
      if (!(prepared instanceof FailedBefore))
        for (const e of earlier) {
          if (e.isOver) continue;
          load!.set('waiting', e.label);
          tasks?.progress(task, { current: 0, max: 0, label: `After ${e.label}` });
          await orStopped(e.over, signal);
        }
      load?.set('waiting');
      return {
        ...(prepared ? { prepared } : {}),
        aheadRun: task,
        ...(load ? { asked: load.id - 1 } : {}),
      };
    };
    return {
      start: (signal, cancel) => {
        stopNow = cancel;
        load?.stops(cancel);
        if (signal.aborted) return Promise.reject(signal.reason);
        const title = label === undefined ? def.title : `Loading ${redactText(label)}`;
        tasks?.begin(frame, title, undefined, true, def.id, options.holds ?? def.holds ?? false, () => stopNow());
        return inFlight(signal, start);
      },
      ...(def.before
        ? {
            again: async (signal, cancel) => {
              stopNow = cancel;
              load?.stops(cancel);
              if (!prepared?.again) return undefined;
              try {
                return (await inFlight(signal, (s) => prepared!.again!(s), true)) ? { prepared } : undefined;
              } catch (e) {
                spent = prepared;
                prepared = new FailedBefore(e);
                return { prepared };
              }
            },
          }
        : {}),
      ended: (outcome) => {
        isOver = true;
        this.#inFlight.delete(task);
        this.#landing.delete(task);
        for (const off of unheard) off();
        tasks?.end(task);
        spent?.dispose(false);
        prepared?.dispose(outcome.ok);
        load?.end(outcome.ok, outcome.ok || outcome.code === 'aborted' ? undefined : outcome.message);
      },
    };
  }

  /** Whether a structure a run names is not there and a load on its way brings it (ui's `awaited`). */
  awaits(def: StructCommand, given: object, ctx: StructCommandContext, options: StructRunOptions): boolean {
    if (!this.loads.isAny) return false;
    const { scope, pressed } = this.#settled(options).standing;
    const who = { pressed: !!pressed, isBehavior: depthOf(scope) > 0, origin: scope.origin };
    const { loads, byName } = waitsFor({ def, given, ...who }, this.loads.pending, this.#names(ctx));
    return byName && loads.length > 0;
  }

  /** The scene's structures by name. */
  #names(ctx: StructCommandContext): SceneNames {
    return {
      model: (ctx.models as { scene?: StructSceneModel }).scene,
      targets: this.targets,
      // (one that several have is there: refused, not waited for)
      isThere: (name) => structuresCalled(name, structuresOf(ctx)).length > 0,
    };
  }

  /**
   * What a group of a page's or a script's waits for (plugin › Loading › A load under way): the loads the same code
   * asked for before it, whatever its runs name. Undefined: nothing. Rejects when one did not land.
   */
  groupWaits(options: StructRunOptions, own: Standing): Promise<void> | undefined {
    const { signal } = options;
    const { origin } = own.scope;
    if (!this.loads.isAny || own.pressed || own.run !== undefined || depthOf(own.scope) > 0) return undefined;
    if (this.#lane?.own === own.scope || (signal && this.#bySignal.has(signal))) return undefined;
    const waits = this.loads.pending.filter((e) => !e.pressed && e.origin === origin);
    if (!waits.length) return undefined;
    return (async () => {
      const stop = signal ? AbortSignal.any([signal, this.#stopped.signal]) : this.#stopped.signal;
      const lost = await firstMissed(waits, (over) => orStopped(over, stop));
      if (lost) throw missed(lost);
    })();
  }

  /** `def.dryRun` as ui's: who asked, the guards and the assets as a run's. */
  async dry<A extends object, V>(
    def: StructCommand,
    args: A,
    ctx: StructCommandContext,
    options: StructRunOptions | undefined,
    work: (ctx: StructCommandContext, options: StructRunOptions) => Promise<V>,
  ): Promise<V> {
    const { standing, options: settled } = this.#settled(options ?? {});
    this.#guard(def, settled);
    if (this.awaitsCanvas(def, args, ctx)) await this.canvasMade(def, args, ctx, settled.signal!);
    return work(this.#scoped(ctx, standing.scope), settled);
  }

  #guard(def: StructCommand, options: StructRunOptions) {
    for (const guard of this.#guards) {
      const refusal = guard(def, options);
      if (refusal) throw codedError(refusal.code, refusal.message, undefined, undefined, refusal.data);
    }
  }

  /** The context a run reads by: its assets judged by its own scope, never the lane's (a run beside the lane) nor none. */
  #scoped(ctx: StructCommandContext, scope: RunScope): StructCommandContext {
    const scoped = this.#scopedAssets;
    return scoped ? { ...ctx, assets: scoped(scope) } : ctx;
  }

  async #run(
    def: StructCommand,
    args: object,
    ctx: StructCommandContext,
    signal: AbortSignal,
    options: StructRunOptions,
    frame: RunFrame,
  ): Promise<StructCommandReturn<unknown>> {
    const run = frame.run;
    const started = performance.now();
    ctx = this.#scoped(ctx, frame.scope);
    const root = this.#rootOf(frame);
    const isRoot = root === frame && !this.#isOfGroup(frame.scope);
    const whole = this.#isOfGroup(root.scope) ? this.#groupRun! : root.run;
    if (options.aheadRun !== undefined) {
      const load = this.#landing.get(options.aheadRun);
      load?.set('building');
      this.#building = options.aheadRun;
      this.tasks?.progress(options.aheadRun, { current: 0, max: 0, label: load ? 'Building' : '' });
    }
    {
      try {
        this.#guard(def, options);
        const asked = def.replacesScene?.(args as never) ? (root.asked ?? this.loads.last) : undefined;
        if (options.prepared instanceof FailedBefore) throw options.prepared.error;
        if (this.awaitsCanvas(def, args, ctx)) await this.canvasMade(def, args, ctx, signal);
        // a quiet run's answer is its caller's; nobody's own is not logged
        const read = options.quiet && frame.scope.origin !== 'person' ? undefined : this.targets?.hear();
        let result: StructCommandReturn<unknown>;
        try {
          result =
            def.effect === 'commit'
              ? await this.#commit(def, args, ctx, signal, options, frame)
              : def.effect === 'history'
                ? await this.#move(def, args, ctx, signal, options, frame)
                : await this.#beside(def, args, ctx, signal, options, frame);
          if (read) result = this.#sayLeftOut(def, args, frame, result, read);
          if (result?.message) result = { ...result, message: redactText(result.message) };
          if (asked !== undefined && result?.changed !== false) this.#replacing.set(whole, asked);
          if (isRoot) this.#sceneReplaced(whole, true);
        } finally {
          read?.end();
        }
        this.#ran(def, args, frame, options.gesture, started, () => ({
          ok: true,
          value: result?.data,
          ...(result?.message ? { message: result.message } : {}),
          result: result ?? {},
        }));
        return result;
      } catch (thrown) {
        const e = inWords(thrown);
        if (isRoot) this.#replacing.delete(whole);
        this.#ran(def, args, frame, options.gesture, started, () => ({
          ok: false,
          code: signal.aborted ? 'aborted' : 'failed',
          message: e instanceof Error ? e.message : String(e),
          ...(isCodedError(e) ? { detail: { message: e.message, code: e.code, data: e.data } } : {}),
        }));
        if (!signal.aborted) {
          const code = isCodedError(e) && e.code.startsWith('struct.') ? (e.code as StructCode) : undefined;
          this.#options.log.write({
            text: e instanceof Error ? e.message : String(e),
            kind: 'error',
            source: def.id.split('.')[0],
            context: { command: def.id, run },
            // what to do about it from the Log: what the error says to try, else the same command again (the status
            // line's Retry)
            // (none for code a deploy took away: only a reload of the page brings it)
            ...(isCodedError(e) && (e.data as { isGone?: true | 'perhaps' } | undefined)?.isGone === true
              ? {}
              : {
                  action: (isCodedError(e) && (e.data as { action?: LogAction } | undefined)?.action) || {
                    label: 'Retry',
                    command: def.id,
                    params: args,
                  },
                }),
            ...(code ? { code } : {}),
            ...(isCodedError(e) && e.detail ? { detail: e.detail } : {}),
          });
        }
        throw e;
      } finally {
        this.#inFlight.delete(run);
        if (options.aheadRun !== undefined && this.#building === options.aheadRun) this.#building = undefined;
        this.tasks?.end(run);
        this.#options.log.endRun(run);
      }
    }
  }

  /**
   * Stops what is in flight (plugin › Lifecycle): new runs are refused, an open group ends as failed (its checkpoint
   * restored), every running run is aborted; resolves once they all settled.
   */
  async stop(): Promise<void> {
    this.#disposed = true;
    this.#stopped.abort(codedError('struct.plugin.disposed', codeMessage('struct.plugin.disposed')));
    const group = this.#group;
    this.#group = undefined;
    group?.finish(true);
    this.#groupAbort?.abort(codedError('struct.plugin.disposed', codeMessage('struct.plugin.disposed')));
    const running = [...this.#inFlight.values()];
    for (const r of running) r.stop.abort(codedError('struct.plugin.disposed', codeMessage('struct.plugin.disposed')));
    // (an engine that never answers a run's taking back is not waited for either)
    let timer: ReturnType<typeof setTimeout> | undefined;
    const late = new Promise<void>((resolve) => {
      timer = setTimeout(resolve, 2 * EndMs);
    });
    await Promise.race([Promise.allSettled([group?.done, ...running.map((r) => r.done)]), late]);
    clearTimeout(timer);
  }

  async dispose(): Promise<void> {
    await this.stop();
    this.#gesture?.end();
    this.#guards = [];
    this.#unbound?.unsubscribe();
    this.#stopsQueries();
    this.#port.idle();
    this.marks.clear();
    this.history.dispose();
  }

  /**
   * A target's parts that selected nothing (plugin › Commands › Runner, What a target leaves out): in a person's answer
   * beside what was done, else in the Log; one a run hands to a run it makes is told once, by the outer.
   */
  #sayLeftOut(
    def: StructCommand,
    args: object,
    frame: RunFrame,
    result: StructCommandReturn<unknown> | undefined,
    read: { has(input: unknown): boolean },
  ): StructCommandReturn<unknown> {
    const said = leftOut(this.targets!, args, read);
    if (!said) return result ?? {};
    const inner = frame.within !== undefined || frame.group !== undefined || this.#isOfGroup(frame.scope);
    if (!inner && frame.scope.origin === 'person') {
      const message = `${(result?.message ?? def.title).replace(/\.?\s*$/, '')}; ${said}`;
      return { ...result, message, leftOut: said };
    }
    const outer = frame.within !== undefined ? this.#inFlight.get(frame.within) : undefined;
    if (frame.quiet || (outer && leftOut(this.targets!, outer.args, read) === said)) return result ?? {};
    const code = 'struct.target.part-nothing';
    const message = codeMessage(code, { parts: said, title: def.title });
    this.#options.log.report(
      { code, severity: 'warning', message, source: def.id },
      { command: def.id, run: frame.run },
    );
    return result ?? {};
  }

  /** A run's end as an occurrence (plugin › Behaviors › Events), made only when someone hears it. */
  #ran(
    def: StructCommand,
    args: object,
    frame: RunFrame,
    gesture: string | undefined,
    started: number,
    result: () => StructResult,
  ) {
    const o = this.observer;
    if (!o?.wants('command')) return;
    const event = {
      run: frame.run,
      id: def.id,
      args,
      origin: frame.scope.origin,
      ...madeBy(frame),
      ...(frame.within !== undefined ? { within: frame.within } : {}),
      ...(frame.group !== undefined ? { group: frame.group } : {}),
      ...(frame.quiet ? { quiet: true as const } : {}),
      ...(frame.passing ? { passing: true as const } : {}),
      ...(gesture !== undefined ? { gesture } : {}),
      ...(gesture !== undefined && this.#gesture?.id === gesture ? { gestureOpen: true as const } : {}),
      result: result(),
      durationMs: performance.now() - started,
    };
    o.emit('command', event, frame.scope, this.#isOfGroup(frame.scope));
  }

  /** A group's end: what it held delivered (committed) or dropped, then its step as a `history` occurrence. */
  #groupEnd(committed: boolean, scope: RunScope, step?: { readonly label: string }) {
    this.#groupScope = undefined;
    this.#ofGroup = new WeakSet();
    if (this.#groupRun !== undefined) {
      this.tasks?.end(this.#groupRun);
      this.#sceneReplaced(this.#groupRun, committed);
    }
    this.#groupRun = undefined;
    this.#laneDone();
    this.observer?.groupEnd(committed);
    if (committed && step) this.#committed(step.label, scope);
  }

  /** A step recorded: a `history` occurrence. */
  #committed(label: string, scope: RunScope, gesture?: string) {
    const o = this.observer;
    if (o?.wants('history'))
      o.emit('history', { kind: 'committed', label, ...(gesture !== undefined ? { gesture } : {}) }, scope);
  }

  /** Undo, redo, a move: its steps as a `history` occurrence. */
  async #move(
    def: StructCommand,
    args: object,
    ctx: StructCommandContext,
    signal: AbortSignal,
    options: StructRunOptions,
    frame: RunFrame,
  ): Promise<StructCommandReturn<unknown>> {
    const before = this.history.lastMove.value;
    // before the document is read for a redo: never a story's step half shown in it
    await this.#port.still();
    this.#port.takeReadAgain();
    let result: StructCommandReturn<unknown>;
    try {
      result = await this.#moves(() => this.#reads(signal, () => def.run(args, ctx, signal, options)));
    } catch (e) {
      this.#sayNotRestored(def.id);
      throw e;
    }
    // a step moved whose cells were not all made again (a read refused, stopped) is moved all the same: said, not failed
    const lost = this.#sayNotRestored(def.id);
    if (lost.length) {
      const said = withLost(result.message ?? def.title, result.data, lost);
      result = { ...result, message: said.message, data: said.data };
    }
    // (what the bytes kept for undo had no room for)
    const names = this.#port.takeReadAgain().filter((n) => !lost.some((l) => l.what === n));
    if (names.length && result.message) result = { ...result, message: `${result.message}. ${readAgainWords(names)}` };
    const move = this.history.lastMove.value;
    if (move && move !== before && this.observer?.wants('history'))
      this.observer.emit(
        'history',
        { kind: move.kind === 'undo' ? 'undone' : 'redone', label: move.steps[0]?.label ?? '' },
        frame.scope,
      );
    return result;
  }

  async #commit(
    def: StructCommand,
    args: object,
    ctx: StructCommandContext,
    signal: AbortSignal,
    options: StructRunOptions,
    frame: RunFrame,
  ): Promise<StructCommandReturn<unknown>> {
    // a story's step still being read makes way for what is loaded now
    if (def.loads) await this.#port.still('reads');
    const within = this.#lane?.context;
    // the run's resolved origin (its scope's, else its own, else a person's), never the raw option
    const by = frame.pressed ? { pressed: true as const } : {};
    const origin: HistoryOrigin = { kind: frame.scope.origin, ...by };
    let historyOrigin = origin;
    const isApart = !within && !!options[NoStep];
    if (!within && !isApart) {
      // A gesture's runs with one coalescing key are one step, its checkpoint taken at the first (EC-134).
      const key =
        options.gesture !== undefined && def.coalesce !== undefined ? `${options.gesture}|${def.coalesce}` : undefined;
      if (this.#gesture && this.#gesture.key !== key) {
        this.#gesture.end();
        this.#gesture = undefined;
      }
      if (key) {
        historyOrigin = { kind: origin.kind, turn: key, ...by };
        if (!this.#gesture) {
          const end = this.history.beginGroup(def.title, historyOrigin);
          const view = this.#holdView();
          // a gesture's runs are one step, told once when it ends (a slider's drag), when any of them changed something
          const gesture = {
            id: options.gesture!,
            key,
            origin: historyOrigin,
            changed: false,
            end: (discard = false) => {
              end({ discard });
              view(!discard);
              if (!discard && gesture.changed) this.#committed(def.title, frame.scope, gesture.id);
            },
          };
          this.#gesture = gesture;
        }
      }
    }
    let outcome: StepOutcome<StructCommandReturn<unknown>>;
    const view = within ? undefined : this.#holdView();
    const work = (context: HistoryContext) => {
      if (within) return this.#reads(signal, () => this.#whole(def.run(args, ctx, signal, options), signal));
      return this.#transaction(async () => {
        this.#laneTitle = def.title;
        this.#enterLane({ ...frame, own: frame.scope, context });
        try {
          return await this.#reads(signal, async () => {
            const result = await this.#ends(def.run(args, ctx, signal, options), signal);
            await this.#finishLane(signal);
            return result;
          });
        } finally {
          this.#leaveLane(frame.run);
        }
      });
    };
    const gesture = historyOrigin.turn ? this.#gesture : undefined;
    const asStep = (by: HistoryOrigin) =>
      this.history.run(
        // a run may name its step ("Preset: Atomic detail"); else the command's title
        (r: StructCommandReturn<unknown>) => (r?.label === undefined ? def.title : redactText(r.label)),
        by,
        isApart ? this.#apart(work) : work,
        {
          ...(within ? { within } : {}),
          changed: isApart ? false : (r) => r.changed !== false,
          // what it changed, History's row beside the label (plugin › History): the run's own, else its text target
          target: (r: StructCommandReturn<unknown>) => r?.target ?? textTarget(args, ctx),
        },
      );
    try {
      outcome = isApart
        ? await this.#aside((by) => asStep(by ?? origin), options[NoStep] === 'again')
        : await asStep(historyOrigin);
    } catch (e) {
      view?.(false);
      if (!within) this.#laneDone();
      throw this.#takenBack(e, def.id);
    }
    view?.(!outcome.failed, !isApart);
    if (!within) {
      this.#laneDone();
      // a gesture's runs are one step: told once it ends, not per run
      if (historyOrigin.turn) {
        if (outcome.step && this.#gesture) this.#gesture.changed = true;
      } else if (!outcome.failed && outcome.step) this.#committed(outcome.step.label, frame.scope);
    }
    if (gesture && !def.addsUp) {
      const same: StructRunOptions = { ...options, [NoStep]: 'again' };
      gesture.again = () => this.#commit(def, args, ctx, this.#stopped.signal, same, frame);
    }
    return isApart ? { ...outcome.value, undoable: false } : outcome.value;
  }

  /**
   * An unrecorded run, given the open gesture's origin to go by: it ends nobody's gesture, and what a hand holds is as
   * the hand has it again before the lane's next.
   */
  async #aside<T>(work: (gesture: HistoryOrigin | undefined) => Promise<T>, isAgain = false): Promise<T> {
    try {
      return await work(this.#gesture?.origin);
    } finally {
      // (what the hand holds is gone: its next run says so)
      if (!isAgain) await this.#gesture?.again?.().catch(() => undefined);
    }
  }

  /** The unrecorded runs and groups asked for and not ended, those that wait too. */
  readonly #asides = new Set<Promise<unknown>>();
  /** The undos and redos asked for, the last one's end. */
  #moved: Promise<unknown> | undefined;

  /** `run`, of a run or group with these options, known as unrecorded until it ends. */
  asked<R>(options: StructRunOptions, run: Promise<R>): Promise<R> {
    if (options[NoStep]) {
      const end = () => this.#asides.delete(run);
      this.#asides.add(run);
      run.then(end, end);
    }
    return run;
  }

  /**
   * An undo or a redo (plugin › History, Outside it): a page writing its scene refuses nobody's. Asked for meanwhile it
   * waits, each one in its turn; with neither under way it runs, or is refused, at once.
   */
  inTurn<R>(move: () => Promise<R>): Promise<R> {
    const before = this.#moved;
    const run = !before && !this.#asides.size ? move() : this.#afterAsides(before).then(move);
    const end = run.then(
      () => undefined,
      () => undefined,
    );
    this.#moved = end;
    void end.then(() => {
      if (this.#moved === end) this.#moved = undefined;
    });
    return run;
  }

  async #afterAsides(before: Promise<unknown> | undefined): Promise<void> {
    await before;
    while (this.#asides.size) await Promise.allSettled([...this.#asides]);
  }

  /** `work` that is no step (`unrecorded`): the history takes nothing for it, so a failure is put back here. */
  #apart<T>(work: (context: HistoryContext) => Promise<T>, isFailed?: (value: T) => boolean) {
    return async (context: HistoryContext): Promise<T> => {
      const saved = this.#port.checkpoint();
      try {
        const value = await work(context);
        if (isFailed?.(value)) await this.#port.restore(saved);
        return value;
      } catch (e) {
        await this.#port.restore(saved);
        throw e;
      }
    };
  }

  /** Work beside the lane that changes the document by right: told to the runs checked meanwhile. */
  async #moves<T>(work: () => Promise<T>): Promise<T> {
    this.#moving++;
    this.#laneEpoch++;
    try {
      return await work();
    } finally {
      this.#moving--;
      this.#laneEpoch++;
    }
  }

  /** A run beside the lane: what it changed checked against its effect (development builds). */
  async #beside(
    def: StructCommand,
    args: object,
    ctx: StructCommandContext,
    signal: AbortSignal,
    options: StructRunOptions,
    frame: RunFrame,
  ): Promise<StructCommandReturn<unknown>> {
    // what the lane's runs before it left for the end (a new representation's layers) is in what it gives out
    if (def.effect === 'output' && frame.lane !== undefined && this.#lane?.run === frame.lane)
      await this.#finishLane(signal);
    if (def.replacesData) {
      // viewing that rebuilds the data level (a snapshot step): one transaction, no effect check, redo dropped
      const reverted = this.#port.watch();
      let result: StructCommandReturn<unknown>;
      try {
        result = await this.#moves(() =>
          this.#transaction(() => this.#reads(signal, () => this.#ends(def.run(args, ctx, signal, options), signal))),
        );
      } catch (e) {
        reverted();
        throw this.#takenBack(e, def.id);
      } finally {
        if (!this.#lane) this.#port.idle();
      }
      // (a step given up, its document as it was: Redo's too)
      if (result.changed !== false) this.dropRedo();
      return result;
    }
    if (def.restores) return this.#moves(() => this.#restoring(def, args, ctx, signal, options));
    const check = this.#options.config.commands.checkEffects && !this.#lane;
    const epoch = this.#laneEpoch;
    const before = check ? this.revision() : undefined;
    const result = await this.#ends(def.run(args, ctx, signal, options), signal);
    // A lane run, an undo or another move of the document meanwhile changed it itself: nothing to say about this run.
    if (before && !this.#lane && !this.#moving && epoch === this.#laneEpoch && !sameRevision(before, this.revision())) {
      const code = 'struct.command.effect';
      this.#options.log.report(
        { code, severity: 'warning', message: codeMessage(code, { id: def.id, effect: def.effect }), source: def.id },
        { command: def.id },
      );
    }
    return result;
  }

  /**
   * A `restores` run (an output in the lane: a video playing a story): the whole document (the tree and every checkpoint
   * level) checkpointed before it and put back after it, on every outcome, outside History; not checked against its
   * effect. The lane holds every commit asked for meanwhile until it is back (plugin › Commands › Effects).
   */
  async #restoring(
    def: StructCommand,
    args: object,
    ctx: StructCommandContext,
    signal: AbortSignal,
    options: StructRunOptions,
  ): Promise<StructCommandReturn<unknown>> {
    const saved = this.#port.checkpoint();
    try {
      return await this.#reads(signal, () => this.#ends(def.run(args, ctx, signal, options), signal));
    } finally {
      try {
        await this.#port.restore(saved, def.title, false);
        this.#sayNotRestored(def.id);
      } catch (e) {
        const code = 'struct.command.restore-failed';
        const message = codeMessage(code, { id: def.id, reason: e instanceof Error ? e.message : String(e) });
        this.#options.log.report({ code, severity: 'warning', message, source: def.id }, { command: def.id });
      }
    }
  }

  /**
   * One engine transaction: the engine's updates inside it are one (its own revert on a throw, then the checkpoint).
   * One reverted for a cell that failed in it fails, saying which (plugin › Reporting › Errors): the engine only logs it.
   */
  #transaction<T>(work: () => Promise<T>): Promise<T> {
    const { engine } = this.#options;
    let value!: T;
    let reverted: readonly State.FailedCell[] | undefined;
    return engine
      .runTask(
        engine.state.data.transaction(
          async () => {
            markTransaction(engine, 1);
            try {
              value = await work();
            } finally {
              markTransaction(engine, -1);
            }
          },
          {
            rethrowErrors: true,
            onReverted: (failed) => {
              reverted = failed;
            },
          },
        ),
      )
      .then(() => {
        if (reverted) throw cellFailed(reverted[0].label, reverted[0].errorText);
        return value;
      });
  }

  #enterLane(lane: Lane) {
    this.#laneEpoch++;
    this.#lane = lane;
    this.#laneOpen = true;
  }

  #leaveLane(run: number) {
    if (this.#lane?.run === run) this.#lane = undefined;
  }

  async #endGroup(failed: boolean) {
    const group = this.#group;
    this.#group = undefined;
    if (!group) return;
    group.finish(failed);
    await group.done;
  }

  /**
   * `config.history.maxCheckpointBytes` over all the kept checkpoints hold (EC-132; plugin › History, Bounds): past it
   * the oldest files go, then the window shrinks (the oldest steps "Too old to undo"), said once; it grows back when one
   * more would fit.
   */
  #bound() {
    const { config, log, engine } = this.#options;
    const { limit, maxCheckpointBytes } = config.history;
    const bound = () => {
      const { undo, redo } = this.history.checkpoints;
      const others = (left: number) =>
        this.levels.list.reduce((n, l) => n + (l.boundHeld?.(Math.max(0, left - n)) ?? 0), 0);
      const all = [...undo, ...redo];
      const fit = boundCheckpoints(all, maxCheckpointBytes, others);
      const each = engine.state.data.cells.size * CheckpointBytesPerCell;
      const fits =
        fit.kept < all.length ? fit.kept - redo.length : fit.bytes + each <= maxCheckpointBytes ? limit : undo.length;
      const kept = Math.min(limit, Math.max(1, fits));
      if (kept === this.history.limits.checkpoints) return;
      this.history.setLimits({ checkpoints: kept });
      if (kept < config.history.limit && !this.#saidDropped) {
        this.#saidDropped = true;
        const code = 'struct.history.checkpoints-dropped';
        log.report({ code, severity: 'warning', message: codeMessage(code, { kept }) });
      }
    };
    const subs = [
      this.history.steps.subscribe(bound),
      this.history.redoable.subscribe(bound),
      this.history.running.subscribe((n) => n === 0 && this.#port.idle()),
    ];
    this.#unbound = { unsubscribe: () => subs.forEach((s) => void s.unsubscribe()) };
  }
}

/** What `work` comes to; rejects at once when `signal` stops it. */
async function orStopped<T>(work: Promise<T>, signal: AbortSignal): Promise<T> {
  work.catch(() => undefined);
  signal.throwIfAborted();
  let stop!: () => void;
  const stopped = new Promise<never>((_, reject) => {
    stop = () => reject(signal.reason);
    signal.addEventListener('abort', stop, { once: true });
  });
  try {
    return await Promise.race([work, stopped]);
  } finally {
    signal.removeEventListener('abort', stop);
  }
}

/** `assets`, each read told by its task's id: whose part it is. */
function listedReads(assets: AssetManager, own: (task: number) => void): AssetManager {
  return Object.assign(Object.create(assets) as AssetManager, {
    resolve: ((asset, type, options) => {
      const task = assets.resolve(asset, type, options);
      own(task.id);
      return task;
    }) as AssetManager['resolve'],
  });
}

/** `StructCommand.before` failed: its run fails with it, at its turn. */
class FailedBefore implements PreparedRun {
  constructor(readonly error: unknown) {}
  dispose() {}
}

/** An answer's message and data with what was not brought back: `data.notRestored`, by name. */
function withLost(message: string, data: unknown, lost: readonly NotRestored[]) {
  return {
    message: `${message.replace(/\.?\s*$/, '')}. Not brought back: ${notRestoredWords(lost)}`,
    data: { ...(typeof data === 'object' ? data : {}), notRestored: lost.map((l) => l.what) },
  };
}

/** An error as it is said: an engine's or a server's words may name a whole address (plugin › Security › Redaction). */
function inWords(e: unknown): unknown {
  if (!(e instanceof Error) || isCodedError(e)) return e;
  const message = redactText(e.message);
  return message === e.message ? e : Object.assign(new Error(message, { cause: e }), { name: e.name });
}

/** "Read again: 1cbs.cif, 1crn.cif and 2 more". */
function readAgainWords(names: readonly string[]) {
  const more = names.length > 3 ? ` and ${names.length - 3} more` : '';
  return `Read again: ${names.slice(0, 3).join(', ')}${more}`;
}

/**
 * A run's `target` argument when it is text ("chain A", "ligand"; a node by its name) or a place as data ("ARG 45 of
 * chain A"): a step's target by default.
 */
function textTarget(args: object, ctx: StructCommandContext): string | undefined {
  const t = (args as { target?: TargetInput }).target;
  return (typeof t === 'string' && t) || isWhereData(t) ? targetWords(t, nodeWords(ctx.models.scene)) : undefined;
}
