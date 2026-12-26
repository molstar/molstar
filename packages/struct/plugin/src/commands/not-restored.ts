/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a restore could not bring back (plugin › History › Reads of a restore): reported, and said in the answer of the
// run it took back.

import { codeMessage } from '../reporting/codes.js';
import { codedError, isCodedError } from '../reporting/errors.js';
import type { StructLog } from '../reporting/log.js';
import { type CheckpointPort, type NotRestored, notRestoredWords } from './checkpoint.js';

export class NotRestoredReport {
  readonly #port: CheckpointPort;
  readonly #log: StructLog;
  readonly #isDisposed: () => boolean;

  constructor(port: CheckpointPort, log: StructLog, isDisposed: () => boolean) {
    this.#port = port;
    this.#log = log;
    this.#isDisposed = isDisposed;
  }

  /** What the latest restore could not bring back, reported (plugin › History › Reads of a restore). */
  say(source: string): readonly NotRestored[] {
    const lost = this.#port.takeNotRestored();
    if (!lost.length || this.#isDisposed()) return [];
    const code = 'struct.history.not-restored';
    this.#log.report({
      code,
      severity: 'warning',
      message: codeMessage(code, { what: notRestoredWords(lost) }),
      source,
    });
    return lost;
  }

  /** What a failed run throws: beside its own error, what its rollback could not bring back. */
  takenBack(e: unknown, source: string): unknown {
    const lost = this.say(source);
    if (!lost.length) return e;
    const own = isCodedError(e) ? e : undefined;
    const { message, data } = withLost(e instanceof Error ? e.message : String(e), own?.data, lost);
    return codedError(own?.code ?? 'struct.history.not-restored', message, own?.detail, e, data);
  }
}

/** An answer's message and data with what was not brought back: `data.notRestored`, by name. */
export function withLost(message: string, data: unknown, lost: readonly NotRestored[]) {
  return {
    message: `${message.replace(/\.?\s*$/, '')}. Not brought back: ${notRestoredWords(lost)}`,
    data: { ...(typeof data === 'object' ? data : {}), notRestored: lost.map((l) => l.what) },
  };
}
