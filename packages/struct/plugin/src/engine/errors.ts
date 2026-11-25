/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

/**
 * A coded error (plugin › Errors): `code` is `struct.<area>.<what>`, `detail` what the engine said. An engine error
 * never leaves the plugin as it was thrown: the bridge wraps it (`wrapEngineError`).
 */
export interface CodedError extends Error {
  readonly code: string;
  readonly detail?: string;
}

class StructCodedError extends Error implements CodedError {
  override name = 'CodedError';
  constructor(
    readonly code: string,
    message: string,
    readonly detail?: string,
    options?: { cause?: unknown },
  ) {
    super(message, options);
  }
}

export function codedError(code: string, message: string, detail?: string, cause?: unknown): CodedError {
  return new StructCodedError(code, message, detail, cause === undefined ? undefined : { cause });
}

export function isCodedError(e: unknown): e is CodedError {
  return e instanceof Error && typeof (e as Partial<CodedError>).code === 'string';
}

/** The engine's message of anything it threw or rejected with (an `Error`, a string, an object with `message`). */
export function engineMessage(e: unknown): string {
  if (e instanceof Error) return e.message;
  if (typeof e === 'string') return e;
  if (e && typeof (e as { message?: unknown }).message === 'string') return (e as { message: string }).message;
  return String(e);
}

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
