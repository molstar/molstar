/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// One log, issues as its entries (plugin › Reporting › Log). `plugin.models.log` is `@molstar/ui`'s `LogModel`, what
// the default UI and a custom one bind; an entry carries the fields reporting adds (`code`, `context`, `action`,
// `count`: ui's entry has them). A repeated entry (the same code, source and run or open) is one entry with its
// `count` (`config.reporting.log.mergeRepeats`, the model's `repeat`); the same text too, so two issues stay two.

import { type ReadonlyState, State } from '@molstar/core/reactive';
import { type LogEntry, type LogInput, type LogKind, LogModel } from '@molstar/ui/log/log-model';
import { isPendingText, loadCodeCatalog, resolveCodeText } from './codes.js';
import type { StructCode } from './errors.js';

/** Which run or which open an entry belongs to. */
export type LogContext = {
  readonly command?: string;
  readonly run?: number;
  readonly open?: number;
};

/** "Retry", "Show issues": a command to run. */
export type LogAction = {
  readonly label: string;
  readonly command: string;
  readonly params?: object;
};

/** A log entry: ui's, its code a cataloged one and its context a run's or an open's. */
export type StructLogEntry = LogEntry & {
  readonly code?: StructCode;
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

const KindOf: Record<StructIssue['severity'], LogKind> = { info: 'info', warning: 'warning', error: 'error' };

export class StructLog {
  /** `plugin.models.log`: ui's model, what views bind. */
  readonly model: LogModel;
  /** The entries with their codes, contexts, actions and counts, oldest first. */
  readonly entries: ReadonlyState<readonly StructLogEntry[]>;
  /** `plugin.issues`: the current open's issues, cleared by the next open. */
  readonly issues: ReadonlyState<readonly StructIssue[]>;

  readonly #options: StructLogOptions;
  /** Entries open to merging, by code, source and context: the entry's id and its run. */
  readonly #repeats = new Map<string, { readonly id: number; readonly run?: number }>();
  readonly #issues = new State<readonly StructIssue[]>([]);
  #open = 0;
  /** Reports whose texts wait for the code catalog's rows (`codeMessage`'s pending texts), in order. */
  #held: Array<() => void> | undefined = undefined;
  #unavailable = false;
  #disposed = false;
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
    this.entries = this.model.entries as ReadonlyState<readonly StructLogEntry[]>;
    loadCodeCatalog().catch(() => undefined); // the texts load beside the plugin's start, not with the first report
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
    if (this.#hold(input.text, () => this.write({ ...input, text: resolveCodeText(input.text) }))) return undefined;
    if (input.kind === 'debug' && !this.#options.debug) return undefined;
    const key = this.#repeatKey(input);
    const repeated = key !== undefined ? this.#repeats.get(key) : undefined;
    if (repeated) {
      // the same one again: its count raised (none when the bound dropped it: written anew)
      const again = this.model.repeat(repeated.id);
      if (again) return again as StructLogEntry;
    }
    const entry = this.model.write(input) as StructLogEntry;
    if (key !== undefined) this.#repeats.set(key, { id: entry.id, run: input.context?.run });
    this.observer?.entry(entry);
    return entry;
  }

  /** An issue: a log entry in the current open (and the current run, if given), listed in `issues`. */
  report(issue: StructIssue, context: LogContext = {}): StructLogEntry | undefined {
    if (this.#hold(issue.message, () => this.report({ ...issue, message: resolveCodeText(issue.message) }, context)))
      return undefined;
    const ctx: LogContext = { ...context, open: context.open ?? this.#open };
    const entry = this.write({
      text: issue.message,
      kind: KindOf[issue.severity],
      code: issue.code,
      context: ctx,
      ...(issue.source !== undefined ? { source: issue.source } : {}),
      ...(issue.hint !== undefined ? { detail: issue.hint } : {}),
    });
    if (ctx.open === this.#open && entry && (entry.count ?? 1) === 1) this.#issues.set([...this.#issues.value, issue]);
    this.observer?.issue(issue);
    return entry;
  }

  /** Forgets the merge keys of a run that ended: a later run's same entry is a new one. */
  endRun(run: number): void {
    for (const [key, e] of this.#repeats) if (e.run === run) this.#repeats.delete(key);
  }

  /**
   * Holds a report whose text is still the code (the rows load lazily) until they are, and every report after it, so
   * the order stays. The entry is then written with its text (as the code if the rows never load).
   */
  #hold(text: string, again: () => void): boolean {
    if (this.#disposed || this.#unavailable) return false;
    if (!this.#held) {
      if (!isPendingText(text)) return false;
      const held: Array<() => void> = (this.#held = []);
      const release = () => {
        this.#held = undefined;
        if (!this.#disposed) for (const f of held) f();
      };
      loadCodeCatalog().then(release, () => {
        this.#unavailable = true;
        release();
      });
    }
    this.#held.push(again);
    return true;
  }

  dispose(): void {
    this.#disposed = true;
    this.#held = undefined;
    this.model.dispose();
    this.#repeats.clear();
  }

  #repeatKey(input: StructLogInput): string | undefined {
    if (this.#options.mergeRepeats === 'off' || input.code === undefined) return undefined;
    const c = input.context;
    if (c?.run === undefined && c?.open === undefined) return undefined;
    // the text too: two issues of one code and source (two residues skipped) are two entries, not a count
    return `${input.code}|${input.source ?? ''}|${c.run ?? ''}|${c.open ?? ''}|${input.kind ?? 'info'}|${input.text}`;
  }
}
