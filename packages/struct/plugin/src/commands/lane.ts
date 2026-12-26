/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The lane as the runner has it (plugin › Commands › Runner): the run or group that holds it, what every lane run does at
// its end, the engine transaction it is, and what else moves the document meanwhile.

import type { State } from '@molstar/core/state';
import type { PluginContext } from '@molstar/engine/context';
import type { HistoryContext } from '@molstar/ui/history/history-model';
import { cellFailed, markTransaction } from '../models/scene-edit.js';
import { codeMessage } from '../reporting/codes.js';
import { codedError } from '../reporting/errors.js';
import type { RunFrame } from './in-flight.js';
import { scopeRank } from './run-scope.js';
import type { RunScope } from './types.js';

/** The lane's top-level run or group: runs inside it are part of its step. */
export interface LaneRun extends RunFrame {
  /** Its scope as it started: `scope` is narrower while an open reads as its file (`narrow`). */
  readonly own: RunScope;
  readonly context: HistoryContext;
}

export class Lane {
  #run: LaneRun | undefined;
  /** Lane runs started and document moves begun or ended, ever: a check beside the lane reads whether one was meanwhile. */
  #epoch = 0;
  /** Runs beside the lane that change the document under way (an undo, a snapshot step, a restore). */
  #moving = 0;
  /** A lane run or group from its start until its step is recorded or restored. */
  #isOpen = false;
  /** The title of the lane's latest run, or its group's label: what a restore after its failure takes back. */
  title = '';
  #idle: (() => void)[] = [];
  #finish: ((signal: AbortSignal) => Promise<void>)[] = [];
  readonly #engine: PluginContext;

  constructor(engine: PluginContext) {
    this.#engine = engine;
  }

  get run(): LaneRun | undefined {
    return this.#run;
  }
  get epoch(): number {
    return this.#epoch;
  }
  /** Whether a run beside the lane that changes the document is under way. */
  get isMoving(): boolean {
    return this.#moving > 0;
  }
  get isOpen(): boolean {
    return this.#isOpen;
  }

  enter(run: LaneRun) {
    this.#epoch++;
    this.#run = run;
    this.#isOpen = true;
  }

  leave(run: number) {
    if (this.#run?.run === run) this.#run = undefined;
  }

  /** Resolves once no lane run or group is open: its transaction applied and its step recorded or restored. */
  idle(): Promise<void> {
    return this.#isOpen ? new Promise((r) => this.#idle.push(r)) : Promise.resolve();
  }

  /** Its run or group is over: recorded or restored. */
  done() {
    this.#isOpen = false;
    for (const r of this.#idle.splice(0)) r();
  }

  /** Work every lane run does after its own, in its transaction and step (`StructFeatureContext.runs.finish`). */
  addFinish(work: (signal: AbortSignal) => Promise<void>): () => void {
    this.#finish = [...this.#finish, work];
    return () => {
      this.#finish = this.#finish.filter((w) => w !== work);
    };
  }

  /** What every lane run does after its own. */
  async finish(signal: AbortSignal) {
    for (const work of this.#finish) await work(signal);
  }

  /**
   * Runs `work` with the lane's reads judged in `scope` (an open's: its file's), then the lane's own again. It narrows
   * only: a scope that would read more than the lane's (`file`, `link` < `url` < `person`, `host`, `script`) is refused
   * (`struct.command.scope-widened`). Outside a lane run there is nothing to narrow: refused the same.
   */
  async narrow<T>(scope: RunScope, work: () => Promise<T>): Promise<T> {
    const lane = this.#run;
    if (!lane || scopeRank(scope.origin) > scopeRank(lane.scope.origin)) {
      const code = 'struct.command.scope-widened';
      throw codedError(code, codeMessage(code, { from: lane?.scope.origin ?? 'none', to: scope.origin }));
    }
    this.#run = { ...lane, scope };
    try {
      return await work();
    } finally {
      if (this.#run?.run === lane.run) this.#run = lane;
    }
  }

  /** Work beside the lane that changes the document by right: told to the runs checked meanwhile. */
  async moves<T>(work: () => Promise<T>): Promise<T> {
    this.#moving++;
    this.#epoch++;
    try {
      return await work();
    } finally {
      this.#moving--;
      this.#epoch++;
    }
  }

  /**
   * One engine transaction: the engine's updates inside it are one (its own revert on a throw, then the checkpoint).
   * One reverted for a cell that failed in it fails, saying which (plugin › Reporting › Errors): the engine only logs it.
   */
  transaction<T>(work: () => Promise<T>): Promise<T> {
    const engine = this.#engine;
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
}
