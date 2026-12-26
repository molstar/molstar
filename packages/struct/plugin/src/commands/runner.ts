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
//
// Its parts, each with its own state: the runs (`in-flight.ts`) and what they stand in (`standing.ts`, `run-scope.ts`),
// what comes before the lane (`ahead.ts`), the lane (`lane.ts`), a commit's and a group's step (`steps.ts`, `groups.ts`),
// what ends a run (`stops.ts`).

import type { AssetManager } from '@molstar/core/util/assets';
import type { PluginContext } from '@molstar/engine/context';
import type { CommandGroupHooks, CommandRefusal, RunOutcome } from '@molstar/ui/commands/types';
import { DefaultHistoryLimits, HistoryModel } from '@molstar/ui/history/history-model';
import type { AheadOf, RunAhead } from '@molstar/ui/commands/manager';
import type { CoreConfig } from '../config.js';
import type { SettleSource } from '../engine/settle.js';
import type { EngineViews } from '../engine/views.js';
import type { RunTasks } from '../models/tasks.js';
import { codeMessage } from '../reporting/codes.js';
import { codedError, isCodedError, type StructCode } from '../reporting/errors.js';
import type { LogAction, StructLog } from '../reporting/log.js';
import type { KeptFiles } from '../security/kept-files.js';
import { redactText } from '../security/text.js';
import { leftOut } from '../selection/numbers-read.js';
import type { StructTargetReader } from '../selection/reader.js';
import { Ahead, FailedBefore } from './ahead.js';
import {
  type Checkpoint,
  CheckpointLevels,
  CheckpointMarks,
  type CheckpointPort,
  checkpointPort,
  type Revision,
  revisionOf,
  sameRevision,
} from './checkpoint.js';
import { Groups } from './groups.js';
import { boundHistory } from './history-bounds.js';
import { type Ambient, madeBy, type RunFrame, type RunObserver, RunsInFlight } from './in-flight.js';
import { Lane } from './lane.js';
import type { Loads } from './loads.js';
import { NotRestoredReport, withLost } from './not-restored.js';
import { narrower } from './run-scope.js';
import { inWords, readAgainWords } from './run-words.js';
import { type RunnerStart, Standings } from './standing.js';
import { Steps } from './steps.js';
import { EndMs, pluginDisposed, RunStops } from './stops.js';
import type {
  RunScope,
  Standing,
  StructCommand,
  StructCommandContext,
  StructCommandReturn,
  StructResult,
  StructRunOptions,
} from './types.js';
import { ViewHolds } from './view-holds.js';

/** Refuses a run before it starts (the security part's link check): a refusal fails it with its code. */
export type RunGuard = (command: StructCommand, options: StructRunOptions) => CommandRefusal | undefined;

export interface RunnerOptions {
  readonly engine: PluginContext;
  readonly config: CoreConfig;
  readonly log: StructLog;
  /** The canvas (`EngineViews`): what a run that needs it waits for while it is made; none: nothing waits. */
  readonly canvas?: Pick<EngineViews, 'status' | 'made'>;
}

export class CommandRunner {
  readonly history: HistoryModel<Checkpoint>;
  /** History's checkpoint port: what a `restores` run is put back with. */
  #port!: CheckpointPort;
  readonly levels = new CheckpointLevels();
  /** Documents a part goes back to in a run (plugin › History › Checkpoint, Marks). */
  readonly marks: CheckpointMarks;
  readonly #options: RunnerOptions;
  #guards: RunGuard[] = [];
  readonly #inFlight = new RunsInFlight();
  readonly #lane: Lane;
  readonly #standings: Standings;
  readonly #stops: RunStops;
  readonly #holds = new ViewHolds(this.levels);
  readonly #notRestored: NotRestoredReport;
  readonly #steps: Steps;
  readonly #groups: Groups;
  readonly #ahead: Ahead;
  readonly #unbound: { unsubscribe(): void };
  #disposed = false;
  /** What hears the runs: set once by the plugin. */
  observer: RunObserver | undefined;
  /** What lists the runs as tasks (plugin › Reporting › Tasks): set once by the plugin. */
  tasks: RunTasks | undefined;
  /** The target reader: what a run's targets left out (plugin › Commands › Runner). */
  targets: StructTargetReader | undefined;

  constructor(options: RunnerOptions) {
    this.#options = options;
    const { config, engine, log } = options;
    this.#lane = new Lane(engine);
    this.#standings = new Standings(this.#lane, this.#inFlight);
    this.#stops = new RunStops(() => engine.queryWork.isGivenUp);
    const slow = (ms: number, step?: string) => {
      if (ms <= config.history.applyBudgetMs) return;
      const label = step ?? this.#lane.title;
      const code = 'struct.history.slow-step';
      log.report({ code, severity: 'info', message: codeMessage(code, { label, ms: Math.round(ms) }) });
    };
    const port = (this.#port = checkpointPort(engine, this.levels, slow, () => this.#files));
    this.marks = new CheckpointMarks(port, () => this.#lane.run !== undefined);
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
    this.#unbound = boundHistory({ history: this.history, port, levels: this.levels, engine, config, log });
    this.#notRestored = new NotRestoredReport(port, log, () => this.#disposed);
    const parts = {
      history: this.history,
      port,
      lane: this.#lane,
      inFlight: this.#inFlight,
      standings: this.#standings,
      stops: this.#stops,
      holds: this.#holds,
      notRestored: this.#notRestored,
      isDisposed: () => this.#disposed,
      tasks: () => this.tasks,
      observer: () => this.observer,
    };
    this.#ahead = new Ahead({
      ...parts,
      loads: () => this.loads,
      targets: () => this.targets,
      mayStart: (def, args, ctx, o) => this.#mayStart(def, args, ctx, o),
      scoped: (ctx, scope) => this.#scoped(ctx, scope),
    });
    this.#steps = new Steps(parts);
    this.#groups = new Groups({
      ...parts,
      steps: this.#steps,
      sceneReplaced: (run, isDone) => this.#ahead.sceneReplaced(run, isDone),
    });
    this.groupHooks = this.#groups.hooks;
    // a page's turn in a run that asks much of the atoms (plugin › Commands › Runner, A stop): it says how far it is,
    // and ends there once it is stopped
    const { queryWork } = engine;
    this.#stopsQueries = queryWork.stopsBy(() => this.signals());
    queryWork.told = (p) => {
      const run = this.#building ?? this.#lane.run?.run;
      if (run !== undefined) this.tasks?.progress(run, { ...p, label: 'Building' });
    };
  }
  readonly #stopsQueries: () => void;
  /** The task of the load that is being built. */
  #building: number | undefined;

  /** The manager's `groupHooks`: a group is one checkpoint and one step (plugin › History, Groups). */
  readonly groupHooks: CommandGroupHooks;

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

  /** What a run or a group with these options may do and who hears of it (`Standings.stands`). */
  stands(options: RunnerStart): Standing {
    return this.#standings.stands(options);
  }

  /** `stands` for a group (`Standings.groupStands`). */
  groupStands(options: RunnerStart, label: string): Standing {
    return this.#standings.groupStands(options, label);
  }

  /** Whether a group is a press's own, not one a run made: ui tells its end (`commands.outcomes`). */
  isTold(group: Standing): boolean {
    return this.#standings.isTold(group);
  }

  /** A run's signal as ui knows it (`Standings.outer`). */
  outer(signal: AbortSignal | undefined): AbortSignal | undefined {
    return this.#standings.outer(signal);
  }

  /** A group's runs take `signal` (`Standings.bindGroup`). */
  bindGroup(signal: AbortSignal, standing: Standing) {
    this.#standings.bindGroup(signal, standing);
  }

  /** The gesture open now, or the group: the same object until it ends. What a gesture's runs keep from its start. */
  get turn(): object | undefined {
    return this.#steps.gesture ?? this.#standings.group;
  }

  /** ui's `endGesture` (`Steps.endGesture`). */
  endGesture(gesture: string, options: { readonly discard: boolean }): void {
    this.#steps.endGesture(gesture, options);
  }

  /** `run`, a view run of the open step's own (`ViewHolds.ofStep`). */
  ofStep<R>(effect: string | undefined, run: () => Promise<R>): Promise<R> {
    return this.#holds.ofStep(effect, run);
  }

  /** `run`, of a run or group with these options, known as unrecorded until it ends (`Steps.asked`). */
  asked<R>(options: StructRunOptions, run: Promise<R>): Promise<R> {
    return this.#steps.asked(options, run);
  }

  /** An undo or a redo, in its turn (`Steps.inTurn`). */
  inTurn<R>(move: () => Promise<R>): Promise<R> {
    return this.#steps.inTurn(move);
  }

  /** Work every lane run does after its own, in its transaction and step (`StructFeatureContext.runs.finish`). */
  addFinish(work: (signal: AbortSignal) => Promise<void>): () => void {
    return this.#lane.addFinish(work);
  }

  /** A guard every run passes first; the returned function removes it. */
  addGuard(guard: RunGuard): () => void {
    this.#guards = [...this.#guards, guard];
    return () => {
      this.#guards = this.#guards.filter((g) => g !== guard);
    };
  }

  /** Runs `work` with the lane's reads judged in `scope`, which narrows only (`Lane.narrow`). */
  narrow<T>(scope: RunScope, work: () => Promise<T>): Promise<T> {
    return this.#lane.narrow(scope, work);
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
    return this.#lane.run?.scope;
  }

  /** What ends a read the engine makes now; `bound`, the plugin's alone (`RunStops.signals`). */
  signals(bound = false): readonly AbortSignal[] {
    return this.#stops.signals(bound);
  }

  /** A group's answer: beside its own error, what its rollback could not bring back. */
  grouped<R>(outcome: Promise<RunOutcome<R>>): Promise<RunOutcome<R>> {
    return this.#groups.grouped(outcome);
  }

  /**
   * The scope of a change made now (plugin › Behaviors › Origin): the narrowest of the lane run's (narrowed: an open's
   * file) and every run in flight, a tie the deepest; none outside any run. Held when it is the open group's.
   */
  ambient(): Ambient | undefined {
    let out = this.#lane.run?.scope;
    for (const { frame } of this.#inFlight.values()) if (!out || narrower(frame.scope, out)) out = frame.scope;
    if (!out) return undefined;
    const group = this.#standings.group;
    return { scope: out, held: !!group && (out === group || out === this.#lane.run?.scope) };
  }

  /** Resolves once no lane run or group is open: its transaction applied and its step recorded or restored. */
  idle(): Promise<void> {
    return this.#lane.idle();
  }

  /** The run reports belong to now: the lane's. */
  current(): RunFrame | undefined {
    return this.#lane.run;
  }

  /** The runs in flight, as settle's source (`command`). */
  readonly settleSource: SettleSource = this.#inFlight.settleSource;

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
        return Promise.reject(pluginDisposed());
      }
      const run = this.#inFlight.next();
      // One made inside another (that run's signal, a group's) has no more than it; else its own scope, never the
      // lane's: a run beside the lane reads as who asked for it.
      const settled = this.#standings.settled(options);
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
        const parent = within ?? (this.#standings.isOfGroup(scope) ? this.#groups.run : options.aheadRun);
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
      this.#standings.started(signal, callerSignal, frame);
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
      await this.#stops.reads(signal, work);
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
    if (this.#lane.isOpen || this.#inFlight.size || !this.#mayStart(def, args, ctx, options)) return undefined;
    return def.unchanged?.(args as never, this.#standings.settled(options).options);
  }

  /** Whether a run goes before the lane at all: not one that has it (a group's, given another run's signal), nor one refused now. */
  #mayStart(def: StructCommand, args: object, ctx: StructCommandContext, options: StructRunOptions): boolean {
    const given = options.signal;
    if (this.#disposed || options.dryRun || given?.aborted || this.#standings.isOfRun(given)) return false;
    const { options: standing } = this.#standings.settled(options);
    return (
      !this.#guards.some((guard) => guard(def, standing)) &&
      (def.when?.(ctx, args as never) ?? true) === true &&
      !def.check?.(args as never, ctx)
    );
  }

  /** What comes before a run waits for the lane, as ui's `ahead` (`Ahead.ahead`). */
  ahead(def: StructCommand, run: RunAhead<StructCommandContext>, ctx: StructCommandContext): AheadOf | undefined {
    return this.#ahead.ahead(def, run, ctx);
  }

  /** Whether a structure a run names is not there and a load on its way brings it (ui's `awaited`). */
  awaits(def: StructCommand, given: object, ctx: StructCommandContext, options: StructRunOptions): boolean {
    return this.#ahead.awaits(def, given, ctx, options);
  }

  /** What a group of a page's or a script's waits for: the loads asked for before it (`Ahead.groupWaits`). */
  groupWaits(options: StructRunOptions, own: Standing): Promise<void> | undefined {
    return this.#ahead.groupWaits(options, own);
  }

  /** `def.dryRun` as ui's: who asked, the guards and the assets as a run's. */
  async dry<A extends object, V>(
    def: StructCommand,
    args: A,
    ctx: StructCommandContext,
    options: StructRunOptions | undefined,
    work: (ctx: StructCommandContext, options: StructRunOptions) => Promise<V>,
  ): Promise<V> {
    const { standing, options: settled } = this.#standings.settled(options ?? {});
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
    const root = this.#inFlight.rootOf(frame);
    const isRoot = root === frame && !this.#standings.isOfGroup(frame.scope);
    const whole = this.#standings.isOfGroup(root.scope) ? this.#groups.run! : root.run;
    if (options.aheadRun !== undefined) {
      const load = this.#ahead.load(options.aheadRun);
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
              ? await this.#steps.commit(def, args, ctx, signal, options, frame)
              : def.effect === 'history'
                ? await this.#move(def, args, ctx, signal, options, frame)
                : await this.#beside(def, args, ctx, signal, options, frame);
          if (read) result = this.#sayLeftOut(def, args, frame, result, read);
          if (result?.message) result = { ...result, message: redactText(result.message) };
          if (asked !== undefined && result?.changed !== false) this.#ahead.replacing(whole, asked);
          if (isRoot) this.#ahead.sceneReplaced(whole, true);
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
        if (isRoot) this.#ahead.notReplaced(whole);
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
    this.#stops.stop();
    const group = this.#groups.stop();
    const running = [...this.#inFlight.values()];
    for (const r of running) r.stop.abort(pluginDisposed());
    // (an engine that never answers a run's taking back is not waited for either)
    let timer: ReturnType<typeof setTimeout> | undefined;
    const late = new Promise<void>((resolve) => {
      timer = setTimeout(resolve, 2 * EndMs);
    });
    await Promise.race([Promise.allSettled([group, ...running.map((r) => r.done)]), late]);
    clearTimeout(timer);
  }

  async dispose(): Promise<void> {
    await this.stop();
    this.#steps.end();
    this.#guards = [];
    this.#unbound.unsubscribe();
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
    const inner = frame.within !== undefined || frame.group !== undefined || this.#standings.isOfGroup(frame.scope);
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
      ...(gesture !== undefined && this.#steps.isOpen(gesture) ? { gestureOpen: true as const } : {}),
      result: result(),
      durationMs: performance.now() - started,
    };
    o.emit('command', event, frame.scope, this.#standings.isOfGroup(frame.scope));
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
      result = await this.#lane.moves(() => this.#stops.reads(signal, () => def.run(args, ctx, signal, options)));
    } catch (e) {
      this.#notRestored.say(def.id);
      throw e;
    }
    // a step moved whose cells were not all made again (a read refused, stopped) is moved all the same: said, not failed
    const lost = this.#notRestored.say(def.id);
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
    if (def.effect === 'output' && frame.lane !== undefined && this.#lane.run?.run === frame.lane)
      await this.#lane.finish(signal);
    if (def.replacesData) {
      // viewing that rebuilds the data level (a snapshot step): one transaction, no effect check, redo dropped
      const reverted = this.#port.watch();
      let result: StructCommandReturn<unknown>;
      try {
        result = await this.#lane.moves(() =>
          this.#lane.transaction(() =>
            this.#stops.reads(signal, () => this.#stops.ends(def.run(args, ctx, signal, options), signal)),
          ),
        );
      } catch (e) {
        reverted();
        throw this.#notRestored.takenBack(e, def.id);
      } finally {
        if (!this.#lane.run) this.#port.idle();
      }
      // (a step given up, its document as it was: Redo's too)
      if (result.changed !== false) this.dropRedo();
      return result;
    }
    if (def.restores) return this.#lane.moves(() => this.#restoring(def, args, ctx, signal, options));
    const check = this.#options.config.commands.checkEffects && !this.#lane.run;
    const epoch = this.#lane.epoch;
    const before = check ? this.revision() : undefined;
    const result = await this.#stops.ends(def.run(args, ctx, signal, options), signal);
    // A lane run, an undo or another move of the document meanwhile changed it itself: nothing to say about this run.
    if (
      before &&
      !this.#lane.run &&
      !this.#lane.isMoving &&
      epoch === this.#lane.epoch &&
      !sameRevision(before, this.revision())
    ) {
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
      return await this.#stops.reads(signal, () => this.#stops.ends(def.run(args, ctx, signal, options), signal));
    } finally {
      try {
        await this.#port.restore(saved, def.title, false);
        this.#notRestored.say(def.id);
      } catch (e) {
        const code = 'struct.command.restore-failed';
        const message = codeMessage(code, { id: def.id, reason: e instanceof Error ? e.message : String(e) });
        this.#options.log.report({ code, severity: 'warning', message, source: def.id }, { command: def.id });
      }
    }
  }
}
