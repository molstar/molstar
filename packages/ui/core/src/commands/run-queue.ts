/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Every run in flight and the lane (commands §4.7): concurrency by effect. DOM-free.

import { batch, type ReadonlyState, State } from '@molstar/core/reactive';
import type { CommandArgs, CommandDefinition, CommandEffect } from './types.js';

/** Where a run is: its command's part loads (commands §4.2.1), it waits for its turn, or its `run` was called. */
export type CommandRunStatus = 'loading' | 'queued' | 'running';

/** A run in flight. */
export interface CommandRun<Ctx> {
  command: CommandDefinition<Ctx>;
  /** What it runs with, a form's too: as given while its part loads, whole after. None for a group. */
  args?: CommandArgs;
  /** Cancel was asked for; the run has not settled yet. */
  cancelling: boolean;
  /** Unique within its manager, in the order runs started. */
  id: number;
  effect: CommandEffect;
  /** `queued`: before its turn (behind another run, an edit, its answer's paint); `running`: its effect may be landing. */
  status: CommandRunStatus;
  /** `cancel(id)` can stop it now: any that waits; a running one unless its command says not (`cancellable`). */
  cancellable: boolean;
  /** Nobody waits on it (a preview, one of a gesture's): no part shows it as working (commands §4.7, `activity`). */
  quiet?: boolean;
  /** The gesture it is part of (commands §4.6): an edit finds its run by it. */
  gesture?: string;
  /** What the run reported last through its options' `onProgress` (commands §4.6). */
  progress?: { current: number; max: number; label?: string };
}

/** How far a run is, 0 to 1; none while it did not say. */
export function progressOf(run: CommandRun<any> | undefined): number | undefined {
  const p = run?.progress;
  return p && p.max > 0 ? Math.min(1, Math.max(0, p.current / p.max)) : undefined;
}

/** Takes the lane: one at a time, in order (commands §4.7). */
export function inLane(effect: CommandEffect): boolean {
  return effect === 'commit' || effect === 'output' || effect === 'history';
}

/** Takes the lane: a lane run that joined it and is not a group's (commands §4.6, `group`). */
function holds(e: Entry<any>): boolean {
  return e.joined && inLane(e.effect) && !e.within;
}

/** Waits for a run's turn, or what comes before it: true when it comes, false when `signal` aborts first. */
export function waitTurn(turn: Promise<unknown>, signal: AbortSignal): Promise<boolean> {
  if (signal.aborted) return Promise.resolve(false);
  return new Promise((resolve) => {
    const onAbort = () => resolve(false);
    signal.addEventListener('abort', onAbort, { once: true });
    // one that fails has come too: who waits reads why from it
    const come = () => {
      signal.removeEventListener('abort', onAbort);
      resolve(true);
    };
    turn.then(come, come);
  });
}

export interface RunEntry<Ctx> {
  readonly id: number;
  readonly command: CommandDefinition<Ctx>;
  /** What it runs with; none for a group. */
  args?: CommandArgs;
  readonly effect: CommandEffect;
  /** The registration it ran under: its outcome reports only while that lasts. */
  readonly owner: object | undefined;
  /** Aborts the run (its controller, or its invocation's). */
  readonly cancel: () => void;
  /** The invocation running it, for the menu's path. */
  readonly invocation?: unknown;
  /** The signal its `run` gets: a run asked for with it comes from inside this one (commands §4.7, nested runs). */
  readonly signal?: AbortSignal;
  /** The group it runs in (commands §4.6, `group`): it passes the lane, never waits for it, and never holds it. */
  readonly within?: object;
  readonly quiet?: boolean;
  readonly gesture?: string;
  /** Its turn in the lane comes after this too: the press's answer is painted (commands §4.7). Asked at the press. */
  readonly paint?: Promise<void>;
  /** Called as it leaves, however it ended. */
  readonly left?: () => void;
  status: CommandRunStatus;
  cancelling: boolean;
  progress?: CommandRun<Ctx>['progress'];
  /** Resolves when the lane reaches it (now, for a run beside the lane). */
  readonly turn: Promise<void>;
}

interface Entry<Ctx> extends RunEntry<Ctx> {
  start(): void;
  /** It is in the lane, or beside it: not before what waits first (its part, the edits before it). */
  joined: boolean;
  painting: boolean;
  /** It as `runs` lists it, the same object until it changes. */
  view?: CommandRun<Ctx>;
}

export type RunInit<Ctx> = Omit<RunEntry<Ctx>, 'id' | 'status' | 'cancelling' | 'turn' | 'progress'>;

/** The runs in flight: `runs` lists every one, `running` the one holding the lane. */
export class RunQueue<Ctx> {
  #nextId = 1;
  #entries: Entry<Ctx>[] = [];
  readonly #runs = new State<readonly CommandRun<Ctx>[]>([]);
  readonly #running = new State<CommandRun<Ctx> | undefined>(undefined);

  get runs(): ReadonlyState<readonly CommandRun<Ctx>[]> {
    return this.#runs.asReadonly;
  }
  get running(): ReadonlyState<CommandRun<Ctx> | undefined> {
    return this.#running.asReadonly;
  }
  /** The run holding the lane, or the first waiting for it; a group's runs pass the lane and are never its head. */
  get laneHead(): RunEntry<Ctx> | undefined {
    return this.#entries.find(holds);
  }
  get entries(): readonly RunEntry<Ctx>[] {
    return this.#entries;
  }

  /**
   * A run is listed: it joins at once, or later (`join`) when something comes before its turn can (`before`: its part
   * loads, or an edit ends): it holds no lane meanwhile, so what it waits for may take it.
   */
  add(init: RunInit<Ctx>, before?: 'loading' | 'queued'): RunEntry<Ctx> {
    let start = () => {};
    const turn = new Promise<void>((r) => {
      start = r;
    });
    const entry: Entry<Ctx> = {
      ...init,
      id: this.#nextId++,
      status: before ?? 'queued',
      cancelling: false,
      turn,
      start,
      joined: false,
      painting: !!init.paint,
    };
    this.#entries = [...this.#entries, entry];
    if (init.paint) {
      const painted = () => {
        entry.painting = false;
        if (this.#advance()) this.#publish();
      };
      init.paint.then(painted, painted);
    }
    if (before) this.#publish();
    else this.join(entry, init.args);
    return entry;
  }

  /** Beside the lane it starts at once; in the lane it waits for every run that joined before it, and for its paint. */
  join(run: RunEntry<Ctx>, args: CommandArgs | undefined): void {
    const entry = run as Entry<Ctx>;
    if (!this.#entries.includes(entry)) return;
    entry.args = args;
    entry.status = 'queued';
    entry.joined = true;
    // the lane is in the order runs joined it
    if (this.#entries.at(-1) !== entry) this.#entries = [...this.#entries.filter((e) => e !== entry), entry];
    if (holds(entry)) this.#advance();
    else this.#start(entry);
    this.#publish(entry);
  }

  /** The lane's first starts, once its answer is painted; whether one did. */
  #advance(): boolean {
    const head = this.#entries.find(holds);
    if (head?.status !== 'queued' || head.painting) return false;
    this.#start(head);
    return true;
  }

  #start(entry: Entry<Ctx>): void {
    entry.status = 'running';
    entry.view = undefined;
    entry.start();
  }

  /** Asked to stop; it stays listed until it settles. */
  cancelling(entry: RunEntry<Ctx>): void {
    if (entry.cancelling || !this.#entries.includes(entry as Entry<Ctx>)) return;
    entry.cancelling = true;
    this.#publish(entry);
  }

  /** The run reported its progress. */
  progress(entry: RunEntry<Ctx>, progress: NonNullable<CommandRun<Ctx>['progress']>): void {
    if (!this.#entries.includes(entry as Entry<Ctx>)) return;
    entry.progress = progress;
    this.#publish(entry);
  }

  /** It settled (or left the queue): the next lane run, if this one held the lane, starts. */
  remove(entry: RunEntry<Ctx>): void {
    if (!this.#entries.includes(entry as Entry<Ctx>)) return;
    this.#entries = this.#entries.filter((e) => e !== entry);
    entry.left?.();
    this.#advance();
    this.#publish();
  }

  /** `changed`: the entry to list anew. */
  #publish(changed?: RunEntry<Ctx>): void {
    if (changed) (changed as Entry<Ctx>).view = undefined;
    const lane = this.#entries.find((e) => holds(e) && e.status === 'running');
    const views = this.#entries.map((e) => (e.view ??= viewOf(e)));
    const head = lane?.view;
    const prev = this.#running.value;
    batch(() => {
      this.#runs.set(views);
      if (prev?.id !== head?.id || prev?.cancelling !== head?.cancelling) this.#running.set(head);
    });
  }
}

function viewOf<Ctx>(e: Entry<Ctx>): CommandRun<Ctx> {
  return {
    command: e.command,
    ...(e.args ? { args: e.args } : {}),
    cancelling: e.cancelling,
    id: e.id,
    effect: e.effect,
    status: e.status,
    cancellable: canCancel(e),
    ...(e.quiet ? { quiet: true } : {}),
    ...(e.gesture !== undefined ? { gesture: e.gesture } : {}),
    ...(e.progress ? { progress: e.progress } : {}),
  };
}

/** Whether a cancel stops it now: what waits always leaves; a running one unless its command cannot stop (§2). */
export function canCancel(e: Pick<RunEntry<any>, 'command' | 'status'>): boolean {
  return e.status !== 'running' || e.command.cancellable !== false;
}
