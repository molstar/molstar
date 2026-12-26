/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The bytes the kept checkpoints may hold (EC-132; plugin › History, Bounds): the history's window follows them.

import type { PluginContext } from '@molstar/engine/context';
import type { HistoryModel } from '@molstar/ui/history/history-model';
import type { CoreConfig } from '../config.js';
import { codeMessage } from '../reporting/codes.js';
import type { StructLog } from '../reporting/log.js';
import {
  boundCheckpoints,
  type Checkpoint,
  CheckpointBytesPerCell,
  type CheckpointLevels,
  type CheckpointPort,
} from './checkpoint.js';

export interface BoundedHistory {
  readonly history: HistoryModel<Checkpoint>;
  readonly port: CheckpointPort;
  readonly levels: CheckpointLevels;
  readonly engine: PluginContext;
  readonly config: CoreConfig;
  readonly log: StructLog;
}

/**
 * `config.history.maxCheckpointBytes` over all the kept checkpoints hold (EC-132; plugin › History, Bounds): past it
 * the oldest files go, then the window shrinks (the oldest steps "Too old to undo"), said once; it grows back when one
 * more would fit.
 */
export function boundHistory({ history, port, levels, engine, config, log }: BoundedHistory): { unsubscribe(): void } {
  let saidDropped = false;
  const { limit, maxCheckpointBytes } = config.history;
  const bound = () => {
    const { undo, redo } = history.checkpoints;
    const others = (left: number) => levels.list.reduce((n, l) => n + (l.boundHeld?.(Math.max(0, left - n)) ?? 0), 0);
    const all = [...undo, ...redo];
    const fit = boundCheckpoints(all, maxCheckpointBytes, others);
    const each = engine.state.data.cells.size * CheckpointBytesPerCell;
    const fits =
      fit.kept < all.length ? fit.kept - redo.length : fit.bytes + each <= maxCheckpointBytes ? limit : undo.length;
    const kept = Math.min(limit, Math.max(1, fits));
    if (kept === history.limits.checkpoints) return;
    history.setLimits({ checkpoints: kept });
    if (kept < config.history.limit && !saidDropped) {
      saidDropped = true;
      const code = 'struct.history.checkpoints-dropped';
      log.report({ code, severity: 'warning', message: codeMessage(code, { kept }) });
    }
  };
  const subs = [
    history.steps.subscribe(bound),
    history.redoable.subscribe(bound),
    history.running.subscribe((n) => n === 0 && port.idle()),
  ];
  return { unsubscribe: () => subs.forEach((s) => void s.unsubscribe()) };
}
