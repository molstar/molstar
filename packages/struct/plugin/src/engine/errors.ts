/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type CodedError, codedError, isCodedError } from '../reporting/errors.js';

// A coded error (plugin › Errors) is the reporting module's (`reporting/errors.ts`), re-exported here for the engine's
// modules. An engine error never leaves the plugin as it was thrown: the bridge wraps it (`wrapEngineError`).
export { type CodedError, codedError, isCodedError };

/** The engine's message of anything it threw or rejected with (an `Error`, a string, an object with `message`). */
export function engineMessage(e: unknown): string {
  if (e instanceof Error) return e.message;
  if (typeof e === 'string') return e;
  if (e && typeof (e as { message?: unknown }).message === 'string') return (e as { message: string }).message;
  return String(e);
}

/** An engine message without the error classes it starts with ("Error: Unexpected token"): a person reads the words. */
export const withoutClass = (message: string) => message.replace(/^(?:\w*(?:Error|Refusal): )+/, '');

/**
 * Wraps what the engine threw: a coded error with `code`, `message` (the plugin's words) and the engine's message as
 * `detail`, the original as `cause`. A coded error passes through unchanged (wrapped once, at the bridge).
 */
export function wrapEngineError(e: unknown, code: string, message = 'The engine failed'): CodedError {
  if (isCodedError(e)) return e;
  return codedError(code, message, engineMessage(e), e);
}

/** Cancellation: never a failure (plugin › Errors). */
export function abortedError(reason?: unknown): CodedError {
  const error = codedError('aborted', 'Aborted', reason === undefined ? undefined : engineMessage(reason));
  (error as { name: string }).name = 'AbortError';
  return error;
}
