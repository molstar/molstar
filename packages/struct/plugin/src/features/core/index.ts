/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The core feature (plugin › Composition, Built-in features): always first, never removed. The plugin makes what it
// stands for (the context, the commands, the history, the log); its commands are undo, redo and the move to a step,
// refused with their reason and code (`when`) while there is nothing to move (plugin › History). Its behaviors:
// `core.behavior.keep-light` (with `config.persist.keep.restore`) keeps the scene for the next visit after each step; `core.behavior.pointer-bindings`
// runs a gesture's command (plugin › Events › Bindings). The keys are the `keys` feature's (plugin › Keys), the tools
// the `tools` feature's (plugin › Tools › Tool mode).

import { derive } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { CommandRefusal } from '@molstar/ui/commands/types';
import type { HistoryModel, HistoryRefusal, UndoResult } from '@molstar/ui/history/history-model';
import type { BehaviorParams, StructBehavior } from '../../behaviors/types.js';
import { PointerBindings } from '../../events/bindings.js';
import type { Checkpoint } from '../../commands/checkpoint.js';
import type { LoadsModel } from '../../commands/loads.js';
import type { StructCommand, StructCommandReturn } from '../../commands/types.js';
import { codedError, type StructCode } from '../../reporting/errors.js';
import type { StructFeature } from '../../spec.js';

const HistoryCodeOf: Record<HistoryRefusal['code'], StructCode> = {
  running: 'struct.history.unsafe',
  'nothing-to-undo': 'struct.history.nothing-to-undo',
  'nothing-to-redo': 'struct.history.nothing-to-redo',
  'not-in-history': 'struct.history.not-in-history',
  latest: 'struct.history.latest',
  'turn-empty': 'struct.history.nothing-to-undo',
  'later-steps': 'struct.history.unsafe',
  unsafe: 'struct.history.unsafe',
  'no-checkpoint': 'struct.history.too-old',
};

/** A history refusal as a run's reason with its code; `running` is the lane's own refusal (ui says it). */
export function historyRefusal(
  history: HistoryModel<Checkpoint>,
  r: HistoryRefusal | undefined,
): CommandRefusal | undefined {
  if (!r || r.code === 'running') return undefined;
  const tooOld = r.code === 'unsafe' && history.steps.value[0]?.unsafeCode === 'too-old';
  return { message: r.reason, code: tooOld ? 'struct.history.too-old' : HistoryCodeOf[r.code] };
}

/** A move's result as a command's: a refusal throws its code. */
function moved(history: HistoryModel<Checkpoint>, r: UndoResult, verb: string): StructCommandReturn<{ step: number }> {
  if (!r.ok) {
    const refusal = historyRefusal(history, r) ?? { message: r.reason, code: HistoryCodeOf[r.code] };
    throw codedError(refusal.code, refusal.message);
  }
  return { message: `${verb} ${r.step.label}`, changed: true, data: { step: r.step.id } };
}

/** The core's commands over the plugin's history. */
export function historyCommands(history: HistoryModel<Checkpoint>, loads: LoadsModel): StructCommand[] {
  const undo: StructCommand = {
    id: 'history.undo',
    title: 'Undo',
    category: 'History',
    effect: 'history',
    shortcut: { key: 'z', mod: true },
    icon: 'undo-2',
    // (a load that is read is the last thing done: stopped, no step, plugin › Loading › A load under way)
    when: () => (loads.undoes ? true : (historyRefusal(history, history.undoBlocked.value) ?? true)),
    whenChanged: derive([history.undoBlocked, loads.state], () => ({})),
    run: async (_args, _ctx, _signal, options) => {
      // (what a run takes back is its own step)
      const load = options.quiet ? undefined : loads.undoes;
      if (!load) return moved(history, await history.undo(), 'Undid');
      loads.cancel(load.id);
      return { message: `Stopped loading ${load.label}`, changed: false };
    },
  };
  const redo: StructCommand = {
    id: 'history.redo',
    title: 'Redo',
    icon: 'redo-2',
    category: 'History',
    effect: 'history',
    shortcut: { key: 'z', mod: true, shift: true },
    when: () =>
      history.canRedo.value ? true : { message: history.labels.nothingToRedo, code: 'struct.history.nothing-to-redo' },
    whenChanged: history.canRedo,
    run: async () => moved(history, await history.redo(), 'Redid'),
  };
  const go: StructCommand<{ step: number }, { step: number }> = {
    id: 'history.go',
    title: 'Go to step',
    category: 'History',
    effect: 'history',
    // refused up front, as undo and redo are (plugin › History): while a change runs, or with nothing to move to
    when: () => {
      const l = history.labels;
      if (history.running.value > 0) return { message: l.running, code: HistoryCodeOf.running };
      if (!history.steps.value.length && !history.redoable.value.length)
        return { message: l.nothingToUndo, code: 'struct.history.nothing-to-undo' };
      return true;
    },
    // a step that is not one to move to: not in the history, the latest already, Start with no step done
    check: (args) => {
      const step = (args as { step?: number }).step ?? 0;
      const l = history.labels;
      const steps = history.steps.value;
      if (step === 0)
        return steps.length ? undefined : { message: l.nothingToUndo, code: 'struct.history.nothing-to-undo' };
      if (steps[0]?.id === step) return { message: l.latest, code: 'struct.history.latest' };
      if (!steps.some((s) => s.id === step) && !history.redoable.value.some((s) => s.id === step))
        return { message: l.notInHistory, code: 'struct.history.not-in-history' };
      return undefined;
    },
    // a step's id (they start at 1), or 0 for Start: before every step (History's "Undo every step")
    params: () => ({ step: PD.Numeric(0, { min: 0, step: 1 }) }),
    run: async ({ step }) => moved(history, await history.moveTo(step === 0 ? undefined : step), 'Moved to'),
  };
  return [undo, redo, go];
}

declare module '../../behaviors/types.js' {
  interface StructBehaviorTable {
    /** Composed with `config.persist.keep.restore` only: each history step runs `session.keep-light` (safe). */
    'core.behavior.keep-light': Record<never, never>;
  }
}

/** Where the history stands (its newest step, how many): a keep that read it need not run again while it holds. */
export function historyMark(history: HistoryModel<Checkpoint>): string {
  const steps = history.steps.value;
  return `${steps[0]?.id ?? ''}:${steps.length}`;
}

/**
 * `core.behavior.keep-light` (composed with `config.persist.keep.restore` only, on then): each step committed, undone or redone runs `session.keep-light`, as the step's
 * origin (the command is `safe`, so a link's step is kept too).
 */
export const KeepLight: StructBehavior<BehaviorParams<'core.behavior.keep-light'>> = {
  id: 'core.behavior.keep-light',
  label: 'Keep the scene for the next visit',
  description: 'After each step, keep the scene (without held files) to restore on the next visit',
  params: {},
  enabled: true,
  triggers: [{ event: 'history' }],
  register(ctx) {
    // debounced: steps while a keep runs are kept once after it, and only when the keep read an older history (as the
    // narrowest step's origin); the command itself waits for the lane before it reads
    let running = false;
    let again = false;
    const keep = () => {
      if (running) {
        again = true;
        return;
      }
      running = true;
      again = false;
      void ctx.run('session.keep-light').then((r) => {
        running = false;
        const read = r.ok ? (r.value as { read?: string } | undefined)?.read : undefined;
        if (again && read !== undefined && read !== historyMark(ctx.models.history) && !ctx.signal.aborted) keep();
      });
    };
    ctx.event('history', keep);
    return { update: () => {}, unregister: () => {} };
  },
};

/** Always: context, commands, history, log (the areas add the settings, the session, the target reader). */
export const Core: StructFeature = {
  id: 'core',
  title: 'Core',
  commands: (ctx) => historyCommands(ctx.models.history, ctx.models.loads),
  behaviors: [KeepLight, PointerBindings],
};
