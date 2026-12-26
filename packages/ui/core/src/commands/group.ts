/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Several runs as one step (commands §4.6, `group`; §4.7): a group takes the lane as one `commit` run and its runs pass
// it; given a running lane run's signal it joins that run. The checkpoint is the host's hooks. DOM-free.
//
// Public: `GroupRun`, `GroupScope`, `GroupOptions` (the barrel). Internal to the manager: `RunGroups`, `GroupFrame`,
// `GroupHost`.

import { inLane, type RunEntry, type RunQueue, waitTurn } from './run-queue.js';
import type {
  CommandDefinition,
  CommandGroupHooks,
  CommandOutcome,
  CommandResult,
  CommandRunOptions,
  RunOutcome,
} from './types.js';

type Failure = Extract<RunOutcome, { ok: false }>;
const aborted: Failure = { ok: false, code: 'aborted', message: 'Aborted.' };

/** `run` bound to a group: its runs pass the group's lane and take its signal and origin unless they give their own. */
export type GroupRun = <T = any>(id: string, args?: object, options?: CommandRunOptions) => Promise<RunOutcome<T>>;

/** What a group's `fn` gets. */
export interface GroupScope {
  readonly signal: AbortSignal;
  readonly run: GroupRun;
  /** A group inside this one: it joins it (no lane, no hooks, no outcome), its signal passed for the caller. */
  group<R>(
    label: string,
    fn: (scope: GroupScope) => Promise<R>,
    options?: Pick<GroupOptions, 'origin' | 'scope'>,
  ): Promise<RunOutcome<R>>;
}

/**
 * A group's own options: `signal` (the caller's cancellation, or a running lane run's to join), `origin` and `scope` (a
 * host's run scope its runs carry, as the origin).
 */
export interface GroupOptions {
  signal?: AbortSignal;
  origin?: string;
  scope?: Readonly<Record<string, unknown>>;
}

/** A group's runs: what they take and what came of them. A joined group is a frame under the one it joined. */
export class GroupFrame {
  readonly #controller: AbortController | undefined;
  readonly #parent: GroupFrame | undefined;
  #failure: Failure | undefined;
  /** The failures of its inner runs that ran. */
  readonly #broken = new WeakSet<Failure>();
  #changed = false;
  #unknown = false;
  #count = 0;
  /** Its inner runs in flight, and those of the frames joined under it. */
  readonly #pending = new Set<Promise<unknown>>();
  /** While false, its bound `run` no longer passes the lane (the group ended): it runs as any run. */
  open = true;
  /** The scope its runs carry unless they give their own (a joined frame's: its parent's). */
  scope: Readonly<Record<string, unknown>> | undefined;

  constructor(
    /** What its runs take, and what a group inside it joins by. */
    readonly signal: AbortSignal,
    readonly origin: string | undefined,
    /** The lane run it holds or joined: a lane run asked for with one of its runs' signals is refused inside it. */
    readonly entry: RunEntry<any>,
    controller?: AbortController,
    parent?: GroupFrame,
  ) {
    this.#controller = controller;
    this.#parent = parent;
    this.scope = parent?.scope;
  }

  #root(): GroupFrame {
    return this.#parent ? this.#parent.#root() : this;
  }

  /** An inner run ran and failed: its host told of that one as it failed (commands §4.10), of a refused one nobody. */
  broke(outcome: Failure): void {
    this.#root().#broken.add(outcome);
  }

  /** Whether this failure is of an inner run that ran. */
  isBroken(outcome: Failure): boolean {
    return this.#root().#broken.has(outcome);
  }

  /** The first inner run that failed, anywhere in the frames it joined. */
  get failure(): Failure | undefined {
    return this.#root().#failure;
  }

  /**
   * Its `changed` (commands §4.6): true when any inner run's was; false when every inner run said false; absent when
   * one did not say, or none ran.
   */
  get changed(): boolean | undefined {
    if (this.#changed) return true;
    return this.#unknown || !this.#count ? undefined : false;
  }

  /** An inner run started: the frame and every frame it joined wait for it before they end. */
  track(run: Promise<unknown>): void {
    for (let f: GroupFrame | undefined = this; f; f = f.#parent) {
      const pending = f.#pending;
      pending.add(run);
      run.finally(() => pending.delete(run));
    }
  }

  /** Every inner run settled, those started while waiting too (an inner run fired and not awaited). */
  async settle(): Promise<void> {
    while (this.#pending.size) await Promise.allSettled([...this.#pending]);
  }

  /** An inner run settled: the first failure aborts the group's signal and is its result. */
  note(outcome: RunOutcome): void {
    if (!outcome.ok) {
      const root = this.#root();
      if (root.#failure) return;
      root.#failure = outcome;
      root.#controller?.abort();
      return;
    }
    const changed = outcome.result.changed;
    for (let f: GroupFrame | undefined = this; f; f = f.#parent) {
      f.#count++;
      if (changed === true) f.#changed = true;
      else if (changed === undefined) f.#unknown = true;
    }
  }
}

/** What the manager lends its groups. */
export interface GroupHost<Ctx> {
  readonly queue: RunQueue<Ctx>;
  /** A run of the group's (the manager's `run`, with the frame its runs pass the lane by). */
  run(id: string, args: object, options: CommandRunOptions, frame: GroupFrame): Promise<RunOutcome>;
  /** The group's one outcome. */
  report(outcome: CommandOutcome<Ctx>): void;
  /** A run's throw as a failure. */
  failure(e: unknown): Failure;
}

/** The groups of one manager, by the signal their runs take. */
export class RunGroups<Ctx> {
  readonly #host: GroupHost<Ctx>;
  readonly #frames = new Map<AbortSignal, GroupFrame>();

  constructor(host: GroupHost<Ctx>) {
    this.#host = host;
  }

  /** The open group whose runs take this signal. */
  frame(signal: AbortSignal | undefined): GroupFrame | undefined {
    const frame = signal ? this.#frames.get(signal) : undefined;
    return frame?.open ? frame : undefined;
  }

  async group<R>(
    label: string,
    fn: (scope: GroupScope) => Promise<R>,
    hooks: CommandGroupHooks | undefined,
    options: GroupOptions,
  ): Promise<RunOutcome<R>> {
    const { signal } = options;
    if (signal?.aborted) return aborted;
    const joined = this.#joinable(signal);
    if (joined) return this.#join(joined, fn, options);
    return this.#take(label, fn, hooks, options);
  }

  /**
   * What a group given `signal` joins (commands §4.6): an open group's frame; the group a running run inside it belongs
   * to (a preset run by a group, a view run inside one); a running lane run. A non-lane run outside any group is not
   * joined: the signal is the caller's cancellation only.
   */
  #joinable(signal: AbortSignal | undefined): { parent: GroupFrame } | { entry: RunEntry<Ctx> } | undefined {
    if (!signal) return undefined;
    const parent = this.frame(signal);
    if (parent) return { parent };
    const entry = this.#host.queue.entries.find((e) => e.signal === signal && e.status === 'running');
    if (!entry) return undefined;
    const within = openFrame(entry.within);
    if (within) return { parent: within };
    return inLane(entry.effect) ? { entry } : undefined;
  }

  /**
   * A group inside a lane run: no lane, no hooks, no outcome. Inside a group, its runs are the group's (a failure fails
   * it, all or nothing); inside another lane run, that run is the step, and the joined group's result is its caller's.
   */
  async #join<R>(
    joined: { parent: GroupFrame } | { entry: RunEntry<Ctx> },
    fn: (scope: GroupScope) => Promise<R>,
    { origin, scope }: Pick<GroupOptions, 'origin' | 'scope'>,
  ): Promise<RunOutcome<R>> {
    let frame: GroupFrame;
    let release = () => {};
    if ('parent' in joined) {
      const { parent } = joined;
      frame = new GroupFrame(parent.signal, origin ?? parent.origin, parent.entry, undefined, parent);
      if (scope !== undefined || origin !== undefined) frame.scope = scope;
    } else {
      const controller = new AbortController();
      const outer = joined.entry.signal as AbortSignal;
      const onAbort = () => controller.abort();
      outer.addEventListener('abort', onAbort, { once: true });
      frame = new GroupFrame(controller.signal, origin, joined.entry, controller);
      frame.scope = scope;
      this.#frames.set(frame.signal, frame);
      release = () => {
        outer.removeEventListener('abort', onAbort);
        this.#frames.delete(frame.signal);
      };
    }
    try {
      const value = await this.#call(frame, fn);
      return frame.failure ?? this.#done(value, frame);
    } finally {
      frame.open = false;
      release();
    }
  }

  /** A group of its own: it takes the lane as one `commit` run titled `label`, its checkpoint the hooks. */
  async #take<R>(
    label: string,
    fn: (scope: GroupScope) => Promise<R>,
    hooks: CommandGroupHooks | undefined,
    options: GroupOptions,
  ): Promise<RunOutcome<R>> {
    const host = this.#host;
    const controller = new AbortController();
    const onAbort = () => controller.abort();
    options.signal?.addEventListener('abort', onAbort, { once: true });
    const command = groupCommand<Ctx>(label);
    const entry = host.queue.add({
      command,
      effect: 'commit',
      owner: undefined,
      signal: controller.signal,
      cancel: () => controller.abort(),
    });
    let frame: GroupFrame | undefined;
    let outcome: RunOutcome<R>;
    try {
      if (entry.status === 'queued' && !(await waitTurn(entry.turn, controller.signal))) {
        outcome = aborted;
      } else {
        frame = new GroupFrame(controller.signal, options.origin, entry, controller);
        frame.scope = options.scope;
        this.#frames.set(frame.signal, frame);
        outcome = await this.#steps(label, fn, hooks, frame);
      }
    } finally {
      if (frame) {
        frame.open = false;
        this.#frames.delete(frame.signal);
      }
      host.queue.remove(entry);
      options.signal?.removeEventListener('abort', onAbort);
    }
    // a person's group is told as a person's run is (commands §4.10)
    if (options.origin === 'person')
      host.report(
        outcome.ok
          ? { kind: 'done', command, result: outcome.result }
          : outcome.code === 'aborted'
            ? { kind: 'cancelled', command }
            : outcome.code === 'blocked'
              ? { kind: 'blocked', command, message: outcome.message }
              : {
                  kind: 'failed',
                  command,
                  message: outcome.message,
                  // the first refusal's code; none for a run that ran, which its host told of as it failed
                  ...(frame?.isBroken(outcome) ? {} : { code: outcome.code }),
                },
      );
    return outcome;
  }

  /** `begin`, `fn`, then `commit` when every inner run succeeded, `rollback` otherwise. */
  async #steps<R>(
    label: string,
    fn: (scope: GroupScope) => Promise<R>,
    hooks: CommandGroupHooks | undefined,
    frame: GroupFrame,
  ): Promise<RunOutcome<R>> {
    const host = this.#host;
    try {
      await hooks?.begin(label, {
        ...(frame.origin !== undefined ? { origin: frame.origin } : {}),
        ...(frame.scope !== undefined ? { scope: frame.scope } : {}),
      });
    } catch (e) {
      // No checkpoint was taken: nothing to restore.
      return host.failure(e);
    }
    if (frame.signal.aborted) {
      await this.#rollback(hooks);
      return aborted;
    }
    const value = await this.#call(frame, fn);
    const failed = frame.failure;
    if (failed) {
      await this.#rollback(hooks);
      return failed;
    }
    try {
      await hooks?.commit();
    } catch (e) {
      await this.#rollback(hooks);
      return host.failure(e);
    }
    return this.#done(value as R, frame);
  }

  /**
   * `fn` with its scope, then every inner run it started, awaited or not; a throw, or the group's signal aborted, fails
   * the frame (the first failure stays).
   */
  async #call<R>(frame: GroupFrame, fn: (scope: GroupScope) => Promise<R>): Promise<R | undefined> {
    const run: GroupRun = (id, args = {}, options = {}) => {
      // A run's own signal is chained with the group's: the group's first failure aborts it too.
      const signal = options.signal ? AbortSignal.any([options.signal, frame.signal]) : frame.signal;
      const given = { ...options, signal };
      const origin = options.origin ?? frame.origin;
      // an origin given alone is not under the group's scope, which names the group's
      const scope = options.scope ?? (options.origin === undefined ? frame.scope : undefined);
      const bound = {
        ...given,
        ...(origin !== undefined ? { origin } : {}),
        ...(scope !== undefined ? { scope } : {}),
      };
      // After the group ended, a kept `run` runs as any run: it no longer passes the lane.
      return this.#host.run(id, args, bound, frame) as Promise<RunOutcome<any>>;
    };
    const group: GroupScope['group'] = (_label, inner, options = {}) =>
      frame.open ? this.#join({ parent: frame }, inner, options) : Promise.resolve(aborted);
    let value: R | undefined;
    try {
      value = await fn({ signal: frame.signal, run, group });
    } catch (e) {
      frame.note(frame.signal.aborted ? aborted : this.#host.failure(e));
    }
    await frame.settle();
    if (frame.signal.aborted) frame.note(aborted);
    return value;
  }

  async #rollback(hooks: CommandGroupHooks | undefined): Promise<void> {
    try {
      await hooks?.rollback();
    } catch {
      // The group's result stays the failure that caused the rollback.
    }
  }

  #done<R>(value: R | undefined, frame: GroupFrame): RunOutcome<R> {
    const changed = frame.changed;
    const result: CommandResult = {
      ...(changed !== undefined ? { changed } : {}),
      ...(value !== undefined ? { data: value } : {}),
    };
    return { ok: true, ...(value !== undefined ? { value } : {}), result };
  }
}

/** The open group a run belongs to, if any. */
export function openFrame(within: object | undefined): GroupFrame | undefined {
  return within instanceof GroupFrame && within.open ? within : undefined;
}

/** The run a group is in `runs` and on `outcomes`: titled by its label, `id` `group`. */
function groupCommand<Ctx>(label: string): CommandDefinition<Ctx> {
  return { id: 'group', title: label, category: 'Group', effect: 'commit', run: () => ({}) };
}
