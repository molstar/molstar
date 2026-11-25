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

import type { AssetManager } from '@molstar/core/util/assets';
import type { PluginContext } from '@molstar/plugin/context';
import type { CommandGroupHooks, CommandRefusal } from '@molstar/ui/commands/types';
import {
  type HistoryContext,
  HistoryModel,
  type HistoryOrigin,
  type StepOutcome,
} from '@molstar/ui/history/history-model';
import type { CoreConfig } from '../config.js';
import type { PendingWork, SettleSource } from '../engine/settle.js';
import { codeMessage } from '../reporting/codes.js';
import { codedError, isCodedError, type StructCode } from '../reporting/errors.js';
import type { StructLog } from '../reporting/log.js';
import {
  type Checkpoint,
  CheckpointBytesPerCell,
  CheckpointLevels,
  checkpointPort,
  type Revision,
  revisionOf,
  sameRevision,
} from './checkpoint.js';
import type {
  RunScope,
  StructCommand,
  StructCommandContext,
  StructCommandReturn,
  StructOrigin,
  StructResult,
  StructRunOptions,
} from './types.js';

/** Refuses a run before it starts (the security part's link check): a refusal fails it with its code. */
export type RunGuard = (command: StructCommand, options: StructRunOptions) => CommandRefusal | undefined;

/** A run the runner holds: its id (the log's and the events' run id), its command and the scope it reads in. */
export interface RunFrame {
  readonly run: number;
  readonly command: string;
  readonly scope: RunScope;
}

/**
 * What hears the runs (the behavior registry, plugin › Behaviors › Events): each run's end and each history move as
 * occurrences, and the lane's bounds, inside which the behaviors' deliveries are held.
 */
export interface RunObserver {
  wants(kind: string): boolean;
  emit(kind: string, event: unknown, scope: RunScope | undefined): void;
  laneBegin(): void;
  laneEnd(committed: boolean, scope: RunScope | undefined): void;
}

export interface RunnerOptions {
  readonly engine: PluginContext;
  readonly config: CoreConfig;
  readonly log: StructLog;
}

/** The lane's top-level run or group: runs inside it are part of its step. */
interface Lane extends RunFrame {
  readonly context: HistoryContext;
}

/** How much an origin may read: a file's or a link's least, a person's or the host's most. */
function scopeRank(origin: StructOrigin): number {
  return origin === 'file' || origin === 'link' ? 0 : origin === 'url' ? 1 : 2;
}

export class CommandRunner {
  readonly history: HistoryModel<Checkpoint>;
  readonly levels = new CheckpointLevels();
  readonly #options: RunnerOptions;
  #guards: RunGuard[] = [];
  #finish: ((signal: AbortSignal) => Promise<void>)[] = [];
  #serial = 0;
  #lane: Lane | undefined;
  /** Lane runs started, ever: a check beside the lane reads whether one started while it ran. */
  #laneEpoch = 0;
  /** The runs in flight, each with what stops it (the plugin's `dispose`) and its end. */
  readonly #inFlight = new Map<
    number,
    { readonly frame: RunFrame; readonly stop: AbortController; done: Promise<unknown> }
  >();
  #gesture: { readonly key: string; readonly end: () => void } | undefined;
  #group: { readonly finish: (failed: boolean) => void; readonly done: Promise<unknown> } | undefined;
  #saidDropped = false;
  #unbound: { unsubscribe(): void } | undefined;
  #disposed = false;
  /** What hears the runs: set once by the plugin. */
  observer: RunObserver | undefined;

  constructor(options: RunnerOptions) {
    this.#options = options;
    const { config, engine, log } = options;
    const port = checkpointPort(engine, this.levels, (ms) => {
      if (ms <= config.history.applyBudgetMs) return;
      const label = this.history.lastMove.value?.steps[0]?.label ?? '';
      const code = 'struct.history.slow-step';
      log.report({ code, severity: 'info', message: codeMessage(code, { label, ms: Math.round(ms) }) });
    });
    this.history = new HistoryModel<Checkpoint>(port, {
      checkpoints: config.history.limit,
      // Undo stays on whatever a checkpoint costs; only one over every byte allowed is not kept (EC-132).
      budget: { ms: Number.POSITIVE_INFINITY, bytes: Number.POSITIVE_INFINITY },
      hardLimit: { ms: Number.POSITIVE_INFINITY, bytes: config.history.maxCheckpointBytes },
    });
    this.#bound();
  }

  /** The manager's `groupHooks`: a group is one checkpoint and one step (plugin › History, Groups). */
  readonly groupHooks: CommandGroupHooks = {
    begin: (label, options) =>
      new Promise<void>((started, failed) => {
        let finish!: (failed: boolean) => void;
        const finished = new Promise<boolean>((r) => {
          finish = r;
        });
        const run = ++this.#serial;
        // the group's own origin (else who asked: a person): its inner runs and engine reads judged so
        const scope: RunScope = { origin: (options?.origin ?? 'person') as StructOrigin };
        const done = this.history
          .group(
            label,
            { kind: 'group' },
            (context) =>
              this.#transaction(async () => {
                this.#enterLane({ run, command: 'group', scope, context });
                started();
                const failed = await finished;
                if (!failed) await this.#finishLane(new AbortController().signal);
                return { failed };
              }),
            { failed: (v) => v.failed },
          )
          .then(
            (o) => {
              this.#leaveLane(run);
              this.#laneEnd(!o.failed, scope, o.step);
              return o;
            },
            (e) => {
              this.#leaveLane(run);
              this.#laneEnd(false, scope);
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

  #scopedAssets: ((scope: RunScope) => AssetManager) | undefined;
  /** Each run by the signal its command was given: a run made with it is that run's (its origin travels with it). */
  readonly #bySignal = new WeakMap<AbortSignal, RunFrame>();

  /** A guard every run passes first; the returned function removes it. */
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
   * The scope of a change made now (plugin › Behaviors › Origin): the lane run's, else the narrowest run in flight
   * (a state changed beside two runs takes the one that may do less), else none: outside any run.
   */
  ambient(): RunScope | undefined {
    if (this.#lane) return this.#lane.scope;
    let out: RunScope | undefined;
    for (const { frame } of this.#inFlight.values())
      if (!out || scopeRank(frame.scope.origin) < scopeRank(out.origin)) out = frame.scope;
    return out;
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
      // A run given another run's signal is part of it (a command composing others): it inherits that run's origin
      // and scope unless it names its own, so a link's run never makes a person's.
      const given = options.callerSignal ?? options.signal;
      const parent =
        options.origin === undefined && options.scope === undefined && given ? this.#bySignal.get(given) : undefined;
      if (parent) options = { ...options, origin: parent.scope.origin, scope: parent.scope };
      // Its own scope, never the lane's: a run beside the lane reads as who asked for it.
      const scope: RunScope = options.scope ?? { origin: options.origin ?? 'person' };
      const frame: RunFrame = { run, command: def.id, scope };
      const stop = new AbortController();
      const signal = AbortSignal.any([callerSignal, stop.signal]);
      this.#bySignal.set(signal, frame);
      // In flight before it starts: a run that ends at once (a guard's refusal) takes itself out in its `finally`.
      const entry = { frame, stop, done: Promise.resolve() as Promise<unknown> };
      this.#inFlight.set(run, entry);
      const done = this.#run(def, args, ctx, signal, options, frame);
      entry.done = done.catch(() => undefined);
      return done;
    };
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
    // its reads judged by its own scope, never the lane's (a run beside the lane) nor none
    const scoped = this.#scopedAssets;
    if (scoped) ctx = { ...ctx, assets: scoped(frame.scope) };
    {
      try {
        for (const guard of this.#guards) {
          const refusal = guard(def, options);
          if (refusal) throw codedError(refusal.code, refusal.message, undefined, undefined, refusal.data);
        }
        const result =
          def.effect === 'commit'
            ? await this.#commit(def, args, ctx, signal, options, frame)
            : def.effect === 'history'
              ? await this.#move(def, args, ctx, signal, options, frame)
              : await this.#beside(def, args, ctx, signal, options);
        this.#ran(def, args, frame, started, () => ({
          ok: true,
          value: result?.data,
          ...(result?.message ? { message: result.message } : {}),
          result: result ?? {},
        }));
        return result;
      } catch (e) {
        this.#ran(def, args, frame, started, () => ({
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
            ...(code ? { code } : {}),
            ...(isCodedError(e) && e.detail ? { detail: e.detail } : {}),
          });
        }
        throw e;
      } finally {
        this.#inFlight.delete(run);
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
    const group = this.#group;
    this.#group = undefined;
    group?.finish(true);
    const running = [...this.#inFlight.values()];
    for (const r of running) r.stop.abort(codedError('struct.plugin.disposed', codeMessage('struct.plugin.disposed')));
    await Promise.allSettled([group?.done, ...running.map((r) => r.done)]);
  }

  async dispose(): Promise<void> {
    await this.stop();
    this.#gesture?.end();
    this.#guards = [];
    this.#unbound?.unsubscribe();
    this.history.dispose();
  }

  /** A run's end as an occurrence (plugin › Behaviors › Events), made only when someone hears it. */
  #ran(def: StructCommand, args: object, frame: RunFrame, started: number, result: () => StructResult) {
    const o = this.observer;
    if (!o?.wants('command')) return;
    const event = {
      run: frame.run,
      id: def.id,
      args,
      origin: frame.scope.origin,
      result: result(),
      durationMs: performance.now() - started,
    };
    o.emit('command', event, frame.scope);
  }

  /** The lane's end to the observer, and its step as a `history` occurrence when it committed one. */
  #laneEnd(committed: boolean, scope: RunScope, step?: { readonly label: string }) {
    const o = this.observer;
    if (!o) return;
    o.laneEnd(committed, scope);
    if (committed && step && o.wants('history')) o.emit('history', { kind: 'committed', label: step.label }, scope);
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
    const result = await def.run(args, ctx, signal, options);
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
    const within = this.#lane?.context;
    const origin: HistoryOrigin = { kind: options.origin ?? 'person' };
    let historyOrigin = origin;
    if (!within) {
      // A gesture's runs with one coalescing key are one step, its checkpoint taken at the first (EC-134).
      const key =
        options.gesture !== undefined && def.coalesce !== undefined ? `${options.gesture}|${def.coalesce}` : undefined;
      if (this.#gesture && this.#gesture.key !== key) {
        this.#gesture.end();
        this.#gesture = undefined;
      }
      if (key) {
        historyOrigin = { kind: origin.kind, turn: key };
        if (!this.#gesture) this.#gesture = { key, end: this.history.beginGroup(def.title, historyOrigin) };
      }
    }
    let outcome: StepOutcome<StructCommandReturn<unknown>>;
    try {
      outcome = await this.history.run(
        // a run may name its step ("Preset: Atomic detail"); else the command's title
        (r: StructCommandReturn<unknown>) => r?.label ?? def.title,
        historyOrigin,
        (context) => {
          if (within) return def.run(args, ctx, signal, options);
          return this.#transaction(async () => {
            this.#enterLane({ ...frame, context });
            try {
              const result = await def.run(args, ctx, signal, options);
              await this.#finishLane(signal);
              return result;
            } finally {
              this.#leaveLane(frame.run);
            }
          });
        },
        { ...(within ? { within } : {}), changed: (r) => r.changed !== false },
      );
    } catch (e) {
      if (!within) this.#laneEnd(false, frame.scope);
      throw e;
    }
    // a gesture's runs are one step: told once it closes, not per run
    if (!within) this.#laneEnd(!outcome.failed, frame.scope, historyOrigin.turn ? undefined : outcome.step);
    return outcome.value;
  }

  /** A run beside the lane: what it changed checked against its effect (development builds). */
  async #beside(
    def: StructCommand,
    args: object,
    ctx: StructCommandContext,
    signal: AbortSignal,
    options: StructRunOptions,
  ): Promise<StructCommandReturn<unknown>> {
    if (def.replacesData) {
      // viewing that rebuilds the data level (a snapshot step): one transaction, no effect check, redo dropped
      const result = await this.#transaction(() => def.run(args, ctx, signal, options));
      this.dropRedo();
      return result;
    }
    const check = this.#options.config.commands.checkEffects && !this.#lane;
    const epoch = this.#laneEpoch;
    const before = check ? this.revision() : undefined;
    const result = await def.run(args, ctx, signal, options);
    // A lane run that started meanwhile changes the document itself: nothing to say about this run.
    if (before && !this.#lane && epoch === this.#laneEpoch && !sameRevision(before, this.revision())) {
      const code = 'struct.command.effect';
      this.#options.log.report(
        { code, severity: 'warning', message: codeMessage(code, { id: def.id, effect: def.effect }), source: def.id },
        { command: def.id },
      );
    }
    return result;
  }

  /** One engine transaction: the engine's updates inside it are one (its own revert on a throw, then the checkpoint). */
  #transaction<T>(work: () => Promise<T>): Promise<T> {
    const { engine } = this.#options;
    let value!: T;
    return engine
      .runTask(
        engine.state.data.transaction(
          async () => {
            value = await work();
          },
          { rethrowErrors: true },
        ),
      )
      .then(() => value);
  }

  #enterLane(lane: Lane) {
    this.#laneEpoch++;
    this.#lane = lane;
    this.observer?.laneBegin();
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
   * `config.history.maxCheckpointBytes` over every kept checkpoint (EC-132): the latest checkpoint's size for each, so
   * past the bytes the window shrinks (the oldest steps "Too old to undo"), said once, and grows back when it fits.
   */
  #bound() {
    const { config, log, engine } = this.#options;
    this.#unbound = this.history.steps.subscribe(() => {
      const each = engine.state.data.cells.size * CheckpointBytesPerCell;
      const fits = each > 0 ? Math.max(1, Math.floor(config.history.maxCheckpointBytes / each)) : config.history.limit;
      const kept = Math.min(config.history.limit, fits);
      if (kept === this.history.limits.checkpoints) return;
      this.history.setLimits({ checkpoints: kept });
      if (kept < config.history.limit && !this.#saidDropped) {
        this.#saidDropped = true;
        const code = 'struct.history.checkpoints-dropped';
        log.report({ code, severity: 'warning', message: codeMessage(code, { kept }) });
      }
    });
  }
}
