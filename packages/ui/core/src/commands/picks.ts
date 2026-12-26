/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A command picked (commands §4.4): its form, its run at once, or its part loaded first (§4.2.1). It has the open
// invocation and the picks that still load: one at a time, but the presses that run.

import { type ReadonlyState, State } from '@molstar/core/reactive';
import { runsAtOnce } from './arguments.js';
import type { CommandBrowser } from './browse.js';
import { blockedNow, effectOf, saysAll, titleOf } from './definition.js';
import { aborted } from './failure.js';
import { errorMessage } from './invocation-model.js';
import { CommandInvocation } from './invocation.js';
import type { ManagerOptions } from './manager-options.js';
import type { OutcomeReports } from './outcome-reports.js';
import type { CommandRegistry } from './registry.js';
import type { RunArguments } from './run-arguments.js';
import { inLane, type RunEntry, type RunQueue, waitTurn } from './run-queue.js';
import type { RunStarter } from './run-starter.js';
import type { CommandArgs, CommandDefinition, CommandOutcome, CommandPreset, CommandResult } from './types.js';
import { refusalOf } from './validate.js';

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

/** What a pick is opened with, inside (`Picks.open`). */
export interface PickHow<Ctx> extends OpenOptions {
  /** A part's press (commands §7). */
  readonly press?: boolean;
  /** A held key's repeat (commands §6.1). */
  readonly repeat?: boolean;
  readonly entry?: RunEntry<Ctx>;
}

/** The end of the run of a pick that ran, also of one that loaded first; at once when that asks or is refused. */
export const endOf = (r: Extract<OpenResult<any>, { kind: 'ran' | 'loading' }>): Promise<unknown> =>
  r.kind === 'ran' ? r.result : r.result.then((then) => (then.kind === 'ran' ? then.result : undefined));

export interface PicksHost<Ctx> {
  readonly options: ManagerOptions<Ctx>;
  readonly registry: CommandRegistry<Ctx>;
  readonly args: RunArguments<Ctx>;
  readonly queue: RunQueue<Ctx>;
  readonly starter: RunStarter<Ctx>;
  readonly reports: OutcomeReports<Ctx>;
  readonly browser: CommandBrowser<Ctx>;
  /** A command's ways in now. */
  presets(command: CommandDefinition<Ctx>): readonly CommandPreset[];
  /** A person's pick that ran is kept in the recents. */
  remember(command: CommandDefinition<Ctx>): void;
}

export class Picks<Ctx> {
  readonly #host: PicksHost<Ctx>;
  readonly #options: ManagerOptions<Ctx>;
  readonly #args: RunArguments<Ctx>;
  readonly #queue: RunQueue<Ctx>;
  readonly #starter: RunStarter<Ctx>;
  readonly #reports: OutcomeReports<Ctx>;
  readonly #active = new State<CommandInvocation<Ctx> | undefined>(undefined);
  /** The picks that still load (§4.2.1), the last one last: every way out goes through its `end`. */
  readonly #pending = new Set<PendingPick>();

  constructor(host: PicksHost<Ctx>) {
    this.#host = host;
    this.#options = host.options;
    this.#args = host.args;
    this.#queue = host.queue;
    this.#starter = host.starter;
    this.#reports = host.reports;
  }

  /** The open invocation, if any. */
  get active(): ReadonlyState<CommandInvocation<Ctx> | undefined> {
    return this.#active.asReadonly;
  }

  /** The run of the open invocation, else of the pick that still loads. */
  get entry(): RunEntry<Ctx> | undefined {
    return this.#entryOf(this.#active.value) ?? [...this.#pending].at(-1)?.entry;
  }

  /** `press`: a part's (§7), asking in a form only where a needed value is left; else it waits its turn, as a `run`. */
  open(command: CommandDefinition<Ctx>, how: PickHow<Ctx>): OpenResult<Ctx> {
    const runs = !!how.press && (runsAtOnce(command) || !this.#args.lacks(command, how.values ?? {}));
    const { tail, preset } = how;
    const way = preset === undefined ? undefined : this.#host.presets(command).find((p) => p.id === preset);
    if (preset !== undefined && !way) return { kind: 'blocked', reason: `${command.title} has no "${preset}".` };
    const given = { ...way?.values, ...how.values };
    const atOnce = runs || runsAtOnce(command);
    // the lane is asked of a whole command: a stub loads beside it
    const loads = !!command.load && atOnce;
    const lane = !loads && inLane(effectOf(command));
    const busy = runs ? undefined : (this.#inFlight() ?? (lane ? this.#queue.laneHead : undefined));
    if (busy) return { kind: 'blocked', reason: `${titleOf(busy.command)} is still running.` };
    const refused = loads ? undefined : this.#starter.laneRefusal(command, undefined);
    if (refused) return { kind: 'blocked', reason: refused };
    const ctx = this.#options.context.value;
    const blocked = blockedNow(command, this.#options.context, { ...how.offered, ...given });
    if (blocked) return { kind: 'blocked', reason: blocked };
    // refused for its values, it loads, closes and drops nothing, and its run says why (asked only where that matters)
    const changes = loads || this.#pending.size > 0 || !!this.#active.value || !!this.#host.browser.browsing.value;
    if (atOnce && changes && saysAll(command) && !('args' in this.#args.prepare(command, given, how.offered, ctx)))
      return { kind: 'ran', result: this.#runNow(command, given, how) };
    if (!atOnce) {
      try {
        this.#args.start(command, { ctx, offered: this.#args.offeredTo(command, how.offered), given });
      } catch (e) {
        return { kind: 'blocked', reason: errorMessage(e) };
      }
    }
    // one pick at a time: what still loads gives way to it; only presses that run wait beside each other
    this.dropPending((p) => !(runs && p.press));
    if (loads) return { kind: 'loading', result: this.#openLoaded(command, given, how) };
    this.#host.browser.end();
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
        offered: this.#args.offeredTo(command, how.offered),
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
          const first = stub ? this.#loaded(command) : this.#starter.beforeRun(command);
          if (!first) return enter(signal);
          const entry = list(signal, stub ? 'loading' : 'queued');
          return waitTurn(first, signal).then(async (ok) => {
            if (!ok) throw new Error('Aborted.');
            await first;
            const args = invocation.args();
            const blocked = blockedNow(command, this.#options.context, args);
            if (blocked) throw new Error(blocked);
            // the loaded command's own check: the stub may have had none
            const problem = stub ? refusalOf(command.check?.(args, options.context.value)) : undefined;
            if (problem) throw new Error(problem.message);
            return enter(signal, entry);
          });
        },
        runOptions: { origin: 'person', onProgress: (p) => this.#starter.progress(this.#entryOf(invocation), p) },
        onSettled: (outcome) => this.#settled(invocation, outcome),
      });
    } catch (e) {
      return { kind: 'blocked', reason: errorMessage(e) };
    }
    const list = (signal: AbortSignal, before?: 'loading' | 'queued') => {
      const paint = this.#starter.painted(command);
      return this.#queue.add(
        {
          command,
          args: invocation.args(),
          effect: effectOf(command),
          owner: this.#host.registry.ownerOf(command),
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
      const refused = this.#starter.laneRefusal(command, undefined);
      if (refused) return Promise.reject(new Error(refused));
      if (listed) this.#queue.join(listed, invocation.args());
      const entry = listed ?? list(signal);
      if (entry.status === 'running') return undefined;
      return waitTurn(entry.turn, signal).then((ok) => {
        if (!ok) throw new Error('Aborted.');
        const blocked = blockedNow(command, this.#options.context, invocation.args());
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
    const ahead = command.load ? undefined : this.#starter.ahead(command, args, options, offered);
    const how = { remember: true, pressed: true, ...(offered ? { offered } : {}), ...(ahead ? { ahead } : {}) };
    return { ahead, start: () => void this.#starter.start(command, args, options, how) };
  }

  /** What still loads to open is left. */
  dropPending(which: (p: PendingPick) => boolean = () => true): void {
    for (const p of [...this.#pending]) if (which(p)) p.end('dropped');
  }

  /** Loads the part, then opens the command, whole now, as any (§4.2.1): it asks, fills in and checks as it will next. */
  async #openLoaded(
    command: CommandDefinition<Ctx>,
    given: CommandArgs,
    how: PickHow<Ctx>,
  ): Promise<OpenedResult<Ctx>> {
    const args = this.#args.now(command, given, how.offered);
    const entry = this.#starter.enlist(command, args, { origin: 'person' }, { pressed: !how.repeat }, 'loading');
    const pending = new PendingPick(command, !!how.press, entry, (end) => {
      this.#pending.delete(pending);
      if (end === 'dropped') this.#queue.remove(entry);
    });
    entry.signal!.addEventListener('abort', () => pending.end('dropped'), { once: true });
    this.#pending.add(pending);
    const load = this.#starter.load(command).then((failed) => {
      pending.end('loaded');
      return failed;
    });
    // left while it loads: said at once, not when the part lands (which nobody waits for any more)
    if ((await pending.ended) === 'dropped') {
      this.#reports.refused(command, aborted, how.shows);
      return { kind: 'dropped' };
    }
    const failed = await load;
    if (failed) {
      this.#queue.remove(entry);
      this.#reports.refused(command, failed, how.shows);
      return { kind: 'blocked', reason: failed.message };
    }
    const r = this.open(command, { ...how, entry }) as OpenedResult<Ctx>;
    // it asks, or cannot run: nothing of it runs
    if (r.kind !== 'ran') this.#queue.remove(entry);
    if (r.kind === 'blocked') this.#reports.refused(command, { code: 'blocked', message: r.reason }, how.shows);
    return r;
  }

  /** Loads the part for a form's run, then waits for what waits before the whole command; rejects saying why not. */
  async #loaded(command: CommandDefinition<Ctx>): Promise<void> {
    const failed = await this.#starter.load(command);
    if (failed) throw new Error(failed.message);
    await this.#starter.beforeRun(command);
  }

  /** Closes the open invocation, and drops what still loads to open. False while it runs: cancel it instead. */
  close(): boolean {
    this.dropPending();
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

  /** Commands going away: their pick that loads is left, their invocation closed. */
  removed(gone: ReadonlySet<CommandDefinition<Ctx>>): void {
    this.dropPending((p) => gone.has(p.command));
    const active = this.#active.value;
    if (active && gone.has(active.command)) {
      active.close();
      this.#active.set(undefined);
    }
  }

  /** Retired for good: the open invocation closes, running or not. */
  retire(): void {
    this.#active.value?.close();
    this.#active.set(undefined);
  }

  /** A command that does not ask, picked (the menu, a key, a button): the person's run (commands §4.6, `origin`). */
  async #runNow(
    command: CommandDefinition<Ctx>,
    given: CommandArgs,
    { offered, entry, repeat }: PickHow<Ctx>,
  ): Promise<CommandResult | undefined> {
    const how = { remember: true, pressed: !repeat, ...(offered ? { offered } : {}), ...(entry ? { entry } : {}) };
    const r = await this.#starter.start(command, given, { origin: 'person' }, how);
    return r.ok ? r.result : undefined;
  }

  /** An invocation settled: the run ends, its outcome is told, and it closes unless it stays to show an error. */
  #settled(invocation: CommandInvocation<Ctx>, outcome: CommandOutcome<Ctx>): void {
    const entry = this.#entryOf(invocation);
    if (entry) this.#queue.remove(entry);
    if (outcome.kind !== 'failed' && this.#active.value === invocation) {
      invocation.close();
      this.#active.set(undefined);
    }
    if (outcome.kind === 'done') this.#host.remember(outcome.command);
    this.#reports.report(
      entry ?? { command: outcome.command, owner: this.#host.registry.ownerOf(outcome.command) },
      outcome,
    );
  }
}
