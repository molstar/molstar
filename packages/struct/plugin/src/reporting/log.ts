/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// One log, issues as its entries (plugin › Reporting › Log). `plugin.models.log` is `@molstar/ui`'s `LogModel`, what
// the default UI and a custom one bind; the four fields reporting adds beside an entry (`code`, `context`, `action`,
// `count`) are kept here by entry id until ui's entry has them, and `entries` reads both. A repeated entry (the same
// code, source and run or open) is one entry with its `count` (`config.reporting.log.mergeRepeats`).

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { type LogEntry, type LogInput, type LogKind, LogModel } from '@molstar/ui/log/log-model';
import type { StructCode } from './errors.js';

/** Which run or which open an entry belongs to. */
export interface LogContext {
  readonly command?: string;
  readonly run?: number;
  readonly open?: number;
}

/** "Retry", "Show issues": a command to run. */
export interface LogAction {
  readonly label: string;
  readonly command: string;
  readonly params?: object;
}

/** A log entry: ui's, with what reporting needs beside it. */
export type StructLogEntry = LogEntry & {
  readonly code?: StructCode;
  /** A repeated entry: how many times, `time` the first. */
  readonly count?: number;
  readonly context?: LogContext;
  readonly action?: LogAction;
};

export interface StructLogInput extends LogInput {
  readonly code?: StructCode;
  readonly context?: LogContext;
  readonly action?: LogAction;
}

/** A report tied to a run, an open or a load: a log entry with its context. */
export interface StructIssue {
  readonly code: StructCode;
  readonly severity: 'info' | 'warning' | 'error';
  readonly message: string;
  readonly hint?: string;
  /** The node, cell or file it is about. */
  readonly source?: string;
}

export interface StructLogOptions {
  /** `config.reporting.log.max`. */
  readonly max: number;
  /** `config.reporting.log.debug`: debug entries kept. */
  readonly debug: boolean;
  /** `config.reporting.log.mergeRepeats`. */
  readonly mergeRepeats: 'per-run' | 'off';
  readonly now?: () => number;
  /** The log's batched write (a microtask by default). */
  readonly schedule?: (fn: () => void) => void;
}

interface Extras {
  code?: StructCode;
  count: number;
  context?: LogContext;
  action?: LogAction;
}

const KindOf: Record<StructIssue['severity'], LogKind> = { info: 'info', warning: 'warning', error: 'error' };

export class StructLog {
  /** `plugin.models.log`: ui's model, what views bind. */
  readonly model: LogModel;
  /** The entries with their codes, contexts, actions and counts, oldest first. */
  readonly entries: ReadonlyState<readonly StructLogEntry[]>;
  /** `plugin.issues`: the current open's issues, cleared by the next open. */
  readonly issues: ReadonlyState<readonly StructIssue[]>;

  readonly #options: StructLogOptions;
  readonly #extras = new Map<number, Extras>();
  /** Entries open to merging, by code, source and context. */
  readonly #repeats = new Map<string, StructLogEntry>();
  readonly #revision = new State(0);
  readonly #issues = new State<readonly StructIssue[]>([]);
  #open = 0;
  /** Told each entry written and each issue reported (`plugin.events.log`, `.issue`). */
  observer: { entry(e: StructLogEntry): void; issue(i: StructIssue): void } | undefined = undefined;

  constructor(options: StructLogOptions) {
    this.#options = options;
    this.model = new LogModel({
      size: options.max,
      ...(options.now ? { now: options.now } : {}),
      ...(options.schedule ? { schedule: options.schedule } : {}),
    });
    this.issues = this.#issues.asReadonly;
    this.entries = derive([this.model.entries, this.#revision], (list) => list.map((e) => this.#withExtras(e)));
  }

  /** The current open: creation is open 0; `beginOpen` starts the next (a session or a file opened). */
  get open(): number {
    return this.#open;
  }

  /** A new open: the issues of the last one are cleared (they stay in the log). Returns its id. */
  beginOpen(): number {
    this.#open++;
    this.#issues.set([]);
    return this.#open;
  }

  /** Writes an entry, or raises the count of the same one in the same run or open. */
  write(input: StructLogInput): StructLogEntry | undefined {
    if (input.kind === 'debug' && !this.#options.debug) return undefined;
    const key = this.#repeatKey(input);
    const repeated = key !== undefined ? this.#repeats.get(key) : undefined;
    if (repeated) {
      const extras = this.#extras.get(repeated.id);
      if (extras) {
        extras.count++;
        this.#revision.set(this.#revision.value + 1);
        return this.#withExtras(repeated);
      }
    }
    const { code, context, action, ...plain } = input;
    const entry = this.model.write(plain);
    if (code !== undefined || context !== undefined || action !== undefined) {
      this.#extras.set(entry.id, {
        count: 1,
        ...(code !== undefined ? { code } : {}),
        ...(context !== undefined ? { context } : {}),
        ...(action !== undefined ? { action } : {}),
      });
      this.#prune();
    }
    if (key !== undefined) this.#repeats.set(key, entry);
    const out = this.#withExtras(entry);
    this.observer?.entry(out);
    return out;
  }

  /** An issue: a log entry in the current open (and the current run, if given), listed in `issues`. */
  report(issue: StructIssue, context: LogContext = {}): StructLogEntry | undefined {
    const ctx: LogContext = { ...context, open: context.open ?? this.#open };
    const entry = this.write({
      text: issue.message,
      kind: KindOf[issue.severity],
      code: issue.code,
      context: ctx,
      ...(issue.source !== undefined ? { source: issue.source } : {}),
      ...(issue.hint !== undefined ? { detail: issue.hint } : {}),
    });
    if (ctx.open === this.#open && entry?.count === 1) this.#issues.set([...this.#issues.value, issue]);
    this.observer?.issue(issue);
    return entry;
  }

  /** Forgets the merge keys of a run that ended: a later run's same entry is a new one. */
  endRun(run: number): void {
    for (const [key, e] of this.#repeats) if (this.#extras.get(e.id)?.context?.run === run) this.#repeats.delete(key);
  }

  dispose(): void {
    this.model.dispose();
    this.#extras.clear();
    this.#repeats.clear();
  }

  #repeatKey(input: StructLogInput): string | undefined {
    if (this.#options.mergeRepeats === 'off' || input.code === undefined) return undefined;
    const c = input.context;
    if (c?.run === undefined && c?.open === undefined) return undefined;
    return `${input.code}|${input.source ?? ''}|${c.run ?? ''}|${c.open ?? ''}|${input.kind ?? 'info'}`;
  }

  #withExtras(e: LogEntry): StructLogEntry {
    const extras = this.#extras.get(e.id);
    return extras ? { ...e, ...extras } : e;
  }

  /** The extras of entries the bound dropped go too (entry ids grow; the oldest kept is the bound's). */
  #prune() {
    if (this.#extras.size <= 2 * this.#options.max) return;
    const ids = [...this.#extras.keys()];
    for (let i = 0; i < ids.length - this.#options.max; i++) this.#extras.delete(ids[i]);
    for (const [key, e] of this.#repeats) if (!this.#extras.has(e.id)) this.#repeats.delete(key);
  }
}
