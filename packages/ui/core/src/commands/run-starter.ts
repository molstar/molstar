/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// One run from its values to its end (commands §4.6, §4.7): what waits before it (its part, the host's work ahead, an
// open transaction), its turn in the lane, the run, and what came of it.

import { effectOf, refusalNow, saysAll, titleOf } from './definition.js';
import { aborted, type Failure, failure } from './failure.js';
import { type GroupFrame, openFrame } from './group.js';
import type { AheadOf, ManagerOptions } from './manager-options.js';
import { isTold, type OutcomeReports } from './outcome-reports.js';
import type { CommandRegistry } from './registry.js';
import type { RunArguments } from './run-arguments.js';
import { inLane, type RunEntry, type RunQueue, waitTurn } from './run-queue.js';
import type { Transactions } from './transactions.js';
import type { CommandArgs, CommandDefinition, CommandOutcome, CommandRunOptions, RunOutcome } from './types.js';

/** The most times one run runs (`AheadOf.again`). */
const MaxRuns = 100;

/** How long a stopped run has to take back what it did (`AheadOf.again`), in ms: then it is given up. */
const StopMs = 5000;

/** How a run of the manager's own starts (`RunStarter.start`): beside what its caller's options say. */
export interface StartHow<Ctx> {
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

/** What `work` comes to, or undefined when it has not in `ms`. */
function atMost<T>(work: Promise<T>, ms: number): Promise<T | undefined> {
  let timer: ReturnType<typeof setTimeout> | undefined;
  const late = new Promise<undefined>((resolve) => {
    timer = setTimeout(() => resolve(undefined), ms);
  });
  return Promise.race([work, late]).finally(() => clearTimeout(timer));
}

export interface RunStarterHost<Ctx> {
  readonly options: ManagerOptions<Ctx>;
  readonly registry: CommandRegistry<Ctx>;
  readonly args: RunArguments<Ctx>;
  readonly queue: RunQueue<Ctx>;
  readonly transactions: Transactions;
  readonly reports: OutcomeReports<Ctx>;
  isRetired(): boolean;
  /** Stops a run, as a person's Cancel does. */
  cancel(id: number): void;
  /** A person's pick that ran is kept in the recents. */
  remember(command: CommandDefinition<Ctx>): void;
}

export class RunStarter<Ctx> {
  readonly #host: RunStarterHost<Ctx>;
  readonly #options: ManagerOptions<Ctx>;
  readonly #args: RunArguments<Ctx>;
  readonly #queue: RunQueue<Ctx>;
  readonly #reports: OutcomeReports<Ctx>;

  constructor(host: RunStarterHost<Ctx>) {
    this.#host = host;
    this.#options = host.options;
    this.#args = host.args;
    this.#queue = host.queue;
    this.#reports = host.reports;
  }

  /**
   * One run from its values to its end, whoever asked and however (commands §2.5, §4.6): what waits before it, its
   * arguments built and checked, the lane's refusal, then the run. What waits first is listed meanwhile (§4.7).
   */
  async start(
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
      if (told && !this.#reports.toldInGesture(command, r, options.gesture)) this.#reports.refused(command, r);
      return over(r);
    };
    if (signal?.aborted) return refuse(aborted);
    if (command.load) {
      // what the stub refuses already loads nothing (§4.2.1); then the whole command goes on as any
      let args = given as CommandArgs;
      if (saysAll(command)) {
        const early = this.#args.prepare(command, given, how.offered, this.#options.context.value);
        if ('args' in early) args = early.args;
        else if (early.code !== 'not-found' || !this.#options.awaited?.(command, args, options)) return refuse(early);
      } else {
        const early = refusalNow(command, this.#options.context, given as CommandArgs);
        if (early) return refuse({ ok: false, code: 'blocked', ...early });
      }
      const load = this.load(command);
      // a dry run changes nothing: it is not listed
      if (!dryRun) entry ??= this.enlist(command, args, options, how, 'loading');
      if (entry && !(await waitTurn(load, entry.signal!))) return refuse(aborted);
      const failed = await load;
      if (failed) return refuse(failed);
    }
    if (!dryRun && !how.frame) ahead ??= this.ahead(command, given as CommandArgs, options, how.offered);
    if (ahead) {
      const args = this.#args.now(command, given as CommandArgs, how.offered);
      entry ??= this.enlist(command, args, options, how, 'loading');
      const { id } = entry;
      const started = ahead.start(entry.signal!, () => this.#host.cancel(id));
      // (stopped before it could be waited for: nobody reads why it ended)
      started.catch(() => undefined);
      if (!(await waitTurn(started, entry.signal!))) return refuse(aborted);
      try {
        options = { ...options, ...(await started) };
      } catch (e) {
        return refuse({ ...failure(e), code: 'blocked' });
      }
    }
    const first = dryRun ? undefined : this.beforeRun(command);
    if (first) {
      entry ??= this.enlist(
        command,
        this.#args.now(command, given as CommandArgs, how.offered),
        options,
        how,
        'queued',
      );
      if (!(await waitTurn(first, entry.signal!))) return refuse(aborted);
    }
    // retired while it waited: nothing runs any more
    if (this.#host.isRetired() || signal?.aborted || entry?.signal!.aborted) return refuse(aborted);
    const ctx = this.#options.context.value;
    const prepared = this.#args.prepare(command, given, how.offered, ctx);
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
    const refused = this.laneRefusal(command, signal, how.frame);
    if (refused) return refuse({ ok: false, code: 'blocked', message: refused });
    if (entry) this.#queue.join(entry, prepared.args);
    else entry = this.enlist(command, prepared.args, options, how);
    for (let runs = 1; ; runs++) {
      const outcome = await this.#execute(entry, prepared.args, options, how);
      if (!ahead?.again) return over(outcome);
      // (a host that never has enough would fill the page's memory)
      if (runs >= MaxRuns)
        return over(failure(new Error(`${titleOf(command)} was run ${runs} times and is not done.`)));
      entry = this.enlist(command, prepared.args, options, how, 'loading');
      const { id } = entry;
      const more = ahead.again(entry.signal!, () => this.#host.cancel(id)).catch(() => undefined);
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
  enlist(
    command: CommandDefinition<Ctx>,
    args: CommandArgs,
    { signal, quiet, gesture }: CommandRunOptions,
    { frame, pressed }: StartHow<Ctx>,
    before?: 'loading' | 'queued',
  ): RunEntry<Ctx> {
    const abort = new AbortController();
    const cancel = () => abort.abort();
    signal?.addEventListener('abort', cancel, { once: true });
    const paint = pressed && !frame ? this.painted(command) : undefined;
    return this.#queue.add(
      {
        command,
        args,
        effect: effectOf(command),
        owner: this.#host.registry.ownerOf(command),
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
      if (remember && outcome.kind === 'done') this.#host.remember(command);
      if (told) this.#reports.report(entry, outcome);
    };
    try {
      if (entry.status === 'queued') {
        if (!(await waitTurn(entry.turn, signal))) {
          this.#queue.remove(entry);
          report({ kind: 'cancelled', command });
          return aborted;
        }
        // The runs ahead changed the context: `when` is asked again at its turn.
        const blocked = refusalNow(command, this.#options.context, args);
        if (blocked) {
          this.#queue.remove(entry);
          report({ kind: 'blocked', command, message: blocked.message });
          return { ok: false, code: 'blocked', ...blocked };
        }
      }
      const onProgress = (p: { current: number; max: number; label?: string }) => {
        this.progress(entry, p);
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

  /** Why a stub's part did not load; none once it is there, the command whole. */
  async load(command: CommandDefinition<Ctx>): Promise<Failure | undefined> {
    if (!command.load) return undefined;
    try {
      await command.load();
    } catch (e) {
      return failure(e);
    }
    // loaded, it says no more that it loads; gone meanwhile (its owner removed), there is nothing to run
    if (this.#host.registry.get(command.id) === command && !('load' in command && command.load)) return undefined;
    return { ok: false, code: 'failed', message: `${titleOf(command)} did not load.` };
  }

  /** What the host does before a run waits for the lane (§4.7). */
  ahead(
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
        const r = this.#args.prepare(command, given, offered, this.#options.context.value);
        return 'args' in r ? r.args : undefined;
      },
    });
  }

  /** The paint a pressed run waits for (§4.7): a `commit` or an `output` one's; what goes beside the lane needs the press. */
  painted(command: CommandDefinition<Ctx>): Promise<void> | undefined {
    const effect = effectOf(command);
    return effect === 'commit' || effect === 'output' ? this.#options.painted?.() : undefined;
  }

  /**
   * Why the lane refuses a run now (§4.7): a `history` run while the lane is busy (never queued, EC-130); a lane run
   * asked for from inside a running lane run that is not a group, or from inside any run of a group (it passes that
   * run's signal), which would wait for itself. A group's run (`frame`) passes the group's lane.
   */
  laneRefusal(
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
   * What a run waits for while a transaction is open (commands §4.8), before the lane; none otherwise. A `history` run
   * (Undo) cancels it first: its optimistic value goes and what it sent is put back with no step, then the run moves
   * through the steps before; one the lane refuses now cancels nothing (its caller asks the lane next). A command that
   * `awaitsEdits` (a save) waits for it to end.
   */
  beforeRun(command: CommandDefinition<Ctx>): Promise<unknown> | undefined {
    if (this.#host.transactions.pending.value === 0) return undefined;
    if (effectOf(command) === 'history')
      return this.laneRefusal(command, undefined) ? undefined : this.#host.transactions.cancelAll();
    return command.awaitsEdits ? this.#host.transactions.idle() : undefined;
  }

  /** A run's progress, in `runs` (commands §4.6); a progress after it settled is dropped. */
  progress(entry: RunEntry<Ctx> | undefined, p: { current: number; max: number; label?: string }): void {
    if (entry) this.#queue.progress(entry, { current: p.current, max: p.max, ...(p.label ? { label: p.label } : {}) });
  }
}
