/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Every run in flight and the lane (commands §4.7): concurrency by effect. DOM-free.

import { batch, type ReadonlyState, State } from '@molstar/core/reactive';
import type { CommandArgs, CommandDefinition, CommandEffect } from './types.js';

/** A run in flight, queued or running. */
export interface CommandRun<Ctx> {
  command: CommandDefinition<Ctx>;
  /** Cancel was asked for; the run has not settled yet. */
  cancelling: boolean;
  /** Unique within its manager, in the order runs started. */
  id: number;
  effect: CommandEffect;
  /** `queued`: in the lane behind another run; `running`: its `run` may be landing its effect. */
  status: 'queued' | 'running';
  /** What the run reported last through its options' `onProgress` (commands §4.6). */
  progress?: { current: number; max: number; label?: string };
}

/** Takes the lane: one at a time, in order (commands §4.7). */
export function inLane(effect: CommandEffect): boolean {
  return effect === 'commit' || effect === 'output' || effect === 'history';
}

/** Takes the lane: a lane run that is not a group's (commands §4.6, `group`). */
function holds(e: Pick<RunEntry<unknown>, 'effect' | 'within'>): boolean {
  return inLane(e.effect) && !e.within;
}

/** Waits for a queued run's turn: true when it comes, false when `signal` aborts first. */
export function waitTurn(turn: Promise<void>, signal: AbortSignal): Promise<boolean> {
  if (signal.aborted) return Promise.resolve(false);
  return new Promise((resolve) => {
    const onAbort = () => resolve(false);
    signal.addEventListener('abort', onAbort, { once: true });
    turn.then(() => {
      signal.removeEventListener('abort', onAbort);
      resolve(true);
    });
  });
}

export interface RunEntry<Ctx> {
  readonly id: number;
  readonly command: CommandDefinition<Ctx>;
  /** What it runs with; none for an invocation's, which has them. */
  readonly args?: CommandArgs;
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
  status: 'queued' | 'running';
  cancelling: boolean;
  progress?: CommandRun<Ctx>['progress'];
  /** Resolves when the lane reaches it (now, for a run beside the lane). */
  readonly turn: Promise<void>;
}

interface Entry<Ctx> extends RunEntry<Ctx> {
  start(): void;
}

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

  /** A run joins: beside the lane it starts at once; in the lane it waits for every lane run before it. */
  add(init: Omit<RunEntry<Ctx>, 'id' | 'status' | 'cancelling' | 'turn'>): RunEntry<Ctx> {
    let start = () => {};
    const turn = new Promise<void>((r) => {
      start = r;
    });
    const waits = holds(init) && !!this.laneHead;
    const entry: Entry<Ctx> = {
      ...init,
      id: this.#nextId++,
      status: waits ? 'queued' : 'running',
      cancelling: false,
      turn,
      start,
    };
    if (!waits) start();
    this.#entries = [...this.#entries, entry];
    this.#publish();
    return entry;
  }

  /** Asked to stop; it stays listed until it settles. */
  cancelling(entry: RunEntry<Ctx>): void {
    if (entry.cancelling || !this.#entries.includes(entry as Entry<Ctx>)) return;
    entry.cancelling = true;
    this.#publish();
  }

  /** The run reported its progress. */
  progress(entry: RunEntry<Ctx>, progress: NonNullable<CommandRun<Ctx>['progress']>): void {
    if (!this.#entries.includes(entry as Entry<Ctx>)) return;
    entry.progress = progress;
    this.#publish();
  }

  /** It settled (or left the queue): the next lane run, if this one held the lane, starts. */
  remove(entry: RunEntry<Ctx>): void {
    if (!this.#entries.includes(entry as Entry<Ctx>)) return;
    this.#entries = this.#entries.filter((e) => e !== entry);
    const head = this.#entries.find(holds);
    if (head && head.status === 'queued') {
      head.status = 'running';
      head.start();
    }
    this.#publish();
  }

  #publish(): void {
    const lane = this.#entries.find((e) => holds(e) && e.status === 'running');
    const views = this.#entries.map(
      (e): CommandRun<Ctx> => ({
        command: e.command,
        cancelling: e.cancelling,
        id: e.id,
        effect: e.effect,
        status: e.status,
        ...(e.progress ? { progress: e.progress } : {}),
      }),
    );
    const head = lane && views[this.#entries.indexOf(lane)];
    const prev = this.#running.value;
    batch(() => {
      this.#runs.set(views);
      if (prev?.id !== head?.id || prev?.cancelling !== head?.cancelling) this.#running.set(head);
    });
  }
}
