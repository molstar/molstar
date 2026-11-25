/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Tasks, the two code systems, one log with issues as its entries. Follows the reporting design (with the commands design,
// Results and errors).

import type { KeyedState, ReadonlyState } from '@molstar/core/reactive';
import type { LogEntry as UiLogEntry, LogModel } from '@molstar/ui/log/log-model';

/** How a run ended, for control flow. */
export type StructErrorCode =
  | 'invalid'
  | 'blocked'
  | 'unavailable'
  | 'not-found'
  | 'ambiguous'
  | 'confirm'
  | 'aborted'
  | 'failed';

/** What exactly happened, for programs and people: `struct.<area>.<what>`, cataloged in the plugin's spec. */
export type StructCode = `struct.${string}`;

/** A report tied to a run, an open or a load: a log entry with its context (the reporting design, One log). */
export interface StructIssue {
  code: StructCode;
  severity: 'info' | 'warning' | 'error';
  message: string;
  hint?: string;
  /** The node, cell or file it is about. */
  source?: string;
}

/** A run's result: never thrown. */
export type StructResult<T = unknown> =
  | { ok: true; changed: boolean; value?: T; message?: string; warnings?: readonly StructIssue[] }
  | {
      ok: false;
      code: StructErrorCode;
      /** The specific code, where one applies (none for `aborted`). */
      detail?: { code: StructCode; data?: unknown };
      message: string;
      hint?: string;
      /** The param the error is about: the sentence puts the caret there. */
      field?: string;
      issues?: readonly StructIssue[];
    };

/** A coded error: what creation and `settle` reject with. */
export interface CodedError extends Error {
  readonly code: StructCode;
  readonly detail?: string;
}

/** A running task: a command run, or engine work inside it. */
export interface StructTask {
  id: string;
  /** "Loading 1CBS", "Computing interactions". */
  label: string;
  /** Nested: a load's download, parse, build. */
  parent?: string;
  /** The command run it belongs to (`plugin.events.command`'s run id). */
  run?: number;
  progress?: { current: number; max: number } | 'indeterminate';
  cancellable: boolean;
  started: number;
}

/** What `plugin.runTask`'s async form is given. */
export interface TaskContext {
  progress(p: { current: number; max: number; label?: string } | 'indeterminate'): void;
  readonly signal: AbortSignal;
}

/** `plugin.runTask`'s options: the caller's signal aborts it too; inside a command run it nests under the run. */
export interface RunTaskOptions {
  signal?: AbortSignal;
  /** Default true. */
  cancellable?: boolean;
  /** Another task to nest under; default the command run it is called in, if any. */
  parent?: string;
}

/** `plugin.models.tasks`: running tasks by id. */
export type TasksModel = KeyedState<string, StructTask>;

/**
 * A log entry: `@molstar/ui`'s, with what reporting needs beside it (the `@molstar/ui` additions: `code`, `context`,
 * `action`, `count`).
 */
export type StructLogEntry = UiLogEntry & {
  readonly code?: StructCode;
  /** A repeated entry: how many times, `time` the last. */
  readonly count?: number;
  /** Which run or which open it belongs to. */
  readonly context?: { command?: string; run?: number; open?: number };
  /** "Retry", "Show issues": a command to run. */
  readonly action?: { label: string; command: string; params?: object };
};

/** `plugin.models.log`: `@molstar/ui`'s `LogModel`, bounded by `config.reporting.log.max`. */
export type StructLog = LogModel;

/** `plugin.issues`: the current open's issues (cleared by the next open). */
export type IssuesState = ReadonlyState<readonly StructIssue[]>;
