/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A commit run as one step of History (plugin › History): its checkpoint and transaction, the gesture whose runs are one
// step, the runs that are no step (`unrecorded`), and an undo's turn after those.

import type { HistoryContext, HistoryModel, HistoryOrigin, StepOutcome } from '@molstar/ui/history/history-model';
import { redactText } from '../security/text.js';
import type { Checkpoint, CheckpointPort } from './checkpoint.js';
import type { RunFrame, RunObserver } from './in-flight.js';
import type { Lane } from './lane.js';
import type { NotRestoredReport } from './not-restored.js';
import { textTarget } from './run-words.js';
import type { RunStops } from './stops.js';
import {
  NoStep,
  type RunScope,
  type StructCommand,
  type StructCommandContext,
  type StructCommandReturn,
  type StructRunOptions,
} from './types.js';
import type { ViewHolds } from './view-holds.js';

export interface StepsHost {
  readonly history: HistoryModel<Checkpoint>;
  readonly port: CheckpointPort;
  readonly lane: Lane;
  readonly stops: RunStops;
  readonly holds: ViewHolds;
  readonly notRestored: NotRestoredReport;
  observer(): RunObserver | undefined;
}

/** The open gesture: its runs with one coalescing key are one step. */
interface Gesture {
  readonly id: string;
  readonly key: string;
  readonly end: (discard?: boolean) => void;
  readonly origin: HistoryOrigin;
  changed: boolean;
  /** Its latest run once more, as no step: what it set is in the gesture's already. */
  again?: () => Promise<unknown>;
}

export class Steps {
  readonly #host: StepsHost;
  #gesture: Gesture | undefined;
  /** The unrecorded runs and groups asked for and not ended, those that wait too. */
  readonly #asides = new Set<Promise<unknown>>();
  /** The undos and redos asked for, the last one's end. */
  #moved: Promise<unknown> | undefined;

  constructor(host: StepsHost) {
    this.#host = host;
  }

  /** The gesture open now: the same object until it ends. */
  get gesture(): object | undefined {
    return this.#gesture;
  }

  /** Whether the gesture open now is this one. */
  isOpen(gesture: string): boolean {
    return this.#gesture?.id === gesture;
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

  /** The plugin ends: the open gesture's step ends with it. */
  end(): void {
    this.#gesture?.end();
  }

  /** A step recorded: a `history` occurrence. */
  committed(label: string, scope: RunScope, gesture?: string) {
    const o = this.#host.observer();
    if (o?.wants('history'))
      o.emit('history', { kind: 'committed', label, ...(gesture !== undefined ? { gesture } : {}) }, scope);
  }

  /** A `commit` run: part of the lane's step it is in, else a step of its own, or a gesture's, or none. */
  async commit(
    def: StructCommand,
    args: object,
    ctx: StructCommandContext,
    signal: AbortSignal,
    options: StructRunOptions,
    frame: RunFrame,
  ): Promise<StructCommandReturn<unknown>> {
    const { history, port, lane, stops, holds, notRestored } = this.#host;
    // a story's step still being read makes way for what is loaded now
    if (def.loads) await port.still('reads');
    const within = lane.run?.context;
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
          const end = history.beginGroup(def.title, historyOrigin);
          const view = holds.hold();
          // a gesture's runs are one step, told once when it ends (a slider's drag), when any of them changed something
          const gesture = {
            id: options.gesture!,
            key,
            origin: historyOrigin,
            changed: false,
            end: (discard = false) => {
              end({ discard });
              view(!discard);
              if (!discard && gesture.changed) this.committed(def.title, frame.scope, gesture.id);
            },
          };
          this.#gesture = gesture;
        }
      }
    }
    let outcome: StepOutcome<StructCommandReturn<unknown>>;
    const view = within ? undefined : holds.hold();
    const work = (context: HistoryContext) => {
      if (within) return stops.reads(signal, () => stops.whole(def.run(args, ctx, signal, options), signal));
      return lane.transaction(async () => {
        lane.title = def.title;
        lane.enter({ ...frame, own: frame.scope, context });
        try {
          return await stops.reads(signal, async () => {
            const result = await stops.ends(def.run(args, ctx, signal, options), signal);
            await lane.finish(signal);
            return result;
          });
        } finally {
          lane.leave(frame.run);
        }
      });
    };
    const gesture = historyOrigin.turn ? this.#gesture : undefined;
    const asStep = (by: HistoryOrigin) =>
      history.run(
        // a run may name its step ("Preset: Atomic detail"); else the command's title
        (r: StructCommandReturn<unknown>) => (r?.label === undefined ? def.title : redactText(r.label)),
        by,
        isApart ? this.apart(work) : work,
        {
          ...(within ? { within } : {}),
          changed: isApart ? false : (r) => r.changed !== false,
          // what it changed, History's row beside the label (plugin › History): the run's own, else its text target
          target: (r: StructCommandReturn<unknown>) => r?.target ?? textTarget(args, ctx),
        },
      );
    try {
      outcome = isApart
        ? await this.aside((by) => asStep(by ?? origin), options[NoStep] === 'again')
        : await asStep(historyOrigin);
    } catch (e) {
      view?.(false);
      if (!within) lane.done();
      throw notRestored.takenBack(e, def.id);
    }
    view?.(!outcome.failed, !isApart);
    if (!within) {
      lane.done();
      // a gesture's runs are one step: told once it ends, not per run
      if (historyOrigin.turn) {
        if (outcome.step && this.#gesture) this.#gesture.changed = true;
      } else if (!outcome.failed && outcome.step) this.committed(outcome.step.label, frame.scope);
    }
    if (gesture && !def.addsUp) {
      const same: StructRunOptions = { ...options, [NoStep]: 'again' };
      gesture.again = () => this.commit(def, args, ctx, stops.plugin, same, frame);
    }
    return isApart ? { ...outcome.value, undoable: false } : outcome.value;
  }

  /**
   * An unrecorded run, given the open gesture's origin to go by: it ends nobody's gesture, and what a hand holds is as
   * the hand has it again before the lane's next.
   */
  async aside<T>(work: (gesture: HistoryOrigin | undefined) => Promise<T>, isAgain = false): Promise<T> {
    try {
      return await work(this.#gesture?.origin);
    } finally {
      // (what the hand holds is gone: its next run says so)
      if (!isAgain) await this.#gesture?.again?.().catch(() => undefined);
    }
  }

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
  apart<T>(work: (context: HistoryContext) => Promise<T>, isFailed?: (value: T) => boolean) {
    const { port } = this.#host;
    return async (context: HistoryContext): Promise<T> => {
      const saved = port.checkpoint();
      try {
        const value = await work(context);
        if (isFailed?.(value)) await port.restore(saved);
        return value;
      } catch (e) {
        await port.restore(saved);
        throw e;
      }
    };
  }
}
