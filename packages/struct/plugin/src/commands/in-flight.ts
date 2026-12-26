/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The runs in flight (plugin › Commands › Runner), by their ids: what each is, what stops it, the run it is part of, and
// what hears their ends.

import type { PendingWork, SettleSource } from '../engine/settle.js';
import { depthOf } from './run-scope.js';
import type { RunScope } from './types.js';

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

/** What made a run (plugin › Commands › Runner, Who is told), as its occurrence and its task say it. */
export const madeBy = (frame: RunFrame): { readonly by?: 'press' | 'behavior' } =>
  frame.pressed ? { by: 'press' } : depthOf(frame.scope) ? { by: 'behavior' } : {};

/** A run in flight, with what stops it (the plugin's `dispose`) and its end. */
export interface RunInFlight {
  readonly frame: RunFrame;
  readonly args: object;
  readonly stop: AbortController;
  done: Promise<unknown>;
}

export class RunsInFlight {
  #serial = 0;
  readonly #runs = new Map<number, RunInFlight>();

  /** An id no run has had: a run's, a group's, or the task of what a run does before the lane. */
  next(): number {
    return ++this.#serial;
  }

  get size(): number {
    return this.#runs.size;
  }

  get(run: number): RunInFlight | undefined {
    return this.#runs.get(run);
  }

  set(run: number, entry: RunInFlight): void {
    this.#runs.set(run, entry);
  }

  delete(run: number): void {
    this.#runs.delete(run);
  }

  values(): Iterable<RunInFlight> {
    return this.#runs.values();
  }

  /** The outermost run or group of a run. */
  rootOf(frame: RunFrame): RunFrame {
    let root = frame;
    for (let up: RunFrame | undefined = frame; up; ) {
      root = up;
      up = up.within === undefined ? undefined : this.#runs.get(up.within)?.frame;
    }
    return root;
  }

  /** The runs in flight, as settle's source (`command`). */
  readonly settleSource: SettleSource = {
    collect: (out: PendingWork[]) => {
      for (const f of this.#runs.values()) out.push({ kind: 'command', label: f.frame.command });
    },
  };
}
