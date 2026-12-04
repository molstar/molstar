/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Scheduler } from '@molstar/core/task';

/**
 * What the engine has started and not finished outside a state update: tasks running, commands dispatched and not
 * resolved, the focus representation's and volume streaming's updates, immediates and timers it queued. A host waits
 * for all of it to be idle (a test's "settled", an image taken after a load) by reading `count` and listening to
 * `onChange`; the state's own updates are `behaviors.state.isUpdating`, the canvas's draws `Canvas3D.isIdle`.
 */
export type PendingWorkKind = 'task' | 'command' | 'focus' | 'streaming' | 'scheduled';

export interface PendingWorkEntry {
  readonly kind: PendingWorkKind;
  readonly label: string;
}

export class PluginPendingWork {
  private readonly entries = new Set<PendingWorkEntry>();
  private listeners: (() => void)[] = [];

  /** The work in flight. */
  get count() {
    return this.entries.size;
  }

  /** The work in flight, oldest first. */
  list(): PendingWorkEntry[] {
    return [...this.entries];
  }

  /** Marks work as started; the returned function marks it done (idempotent). */
  begin(kind: PendingWorkKind, label: string): () => void {
    const entry: PendingWorkEntry = { kind, label };
    this.entries.add(entry);
    this.changed();
    return () => {
      if (this.entries.delete(entry)) this.changed();
    };
  }

  /** `promise`, counted until it settles. */
  track<T>(kind: PendingWorkKind, label: string, promise: Promise<T>): Promise<T> {
    const done = this.begin(kind, label);
    return promise.finally(done);
  }

  /**
   * Runs `fn` after `delayMs` (a timer), or as an immediate when no delay is given, counted as `scheduled` until it ran
   * or was cancelled; returns the cancel.
   */
  schedule(label: string, fn: () => void, delayMs?: number): () => void {
    const done = this.begin('scheduled', label);
    const run = () => {
      try {
        fn();
      } finally {
        done();
      }
    };
    if (delayMs === undefined) {
      const handle = Scheduler.setImmediate(run);
      return () => {
        // the handle's type depends on the platform's immediates
        Scheduler.clearImmediate(handle as never);
        done();
      };
    }
    const handle = setTimeout(run, delayMs);
    return () => {
      clearTimeout(handle);
      done();
    };
  }

  /** Told after every change of the work in flight; returns the unlisten. */
  onChange(fn: () => void): () => void {
    this.listeners.push(fn);
    return () => {
      const i = this.listeners.indexOf(fn);
      if (i >= 0) this.listeners.splice(i, 1);
    };
  }

  dispose() {
    this.entries.clear();
    this.listeners = [];
  }

  private changed() {
    for (const fn of this.listeners.slice()) fn();
  }
}
