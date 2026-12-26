/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Coded errors (plugin › Errors; plugin › Reporting › Codes): what creation, `settle` and a command's `run` throw. A
// command's throw reaches its caller as `failed` with the error's `code` and `data` as the outcome's `detail` (ui's
// `run`), so a host reads a code, never the words.

import { redactText } from '../security/text.js';

/** A specific code, `struct.<area>.<what>`, cataloged in the plugin's spec (plugin › Codes). */
export type StructCode = `struct.${string}`;

/**
 * A coded error: `code` the specific code, `detail` what an engine or a lower layer said, `data` for a program. Its
 * message has no password or query of an address, whatever it was made from (plugin › Security › Redaction).
 */
export interface CodedError extends Error {
  readonly code: string;
  readonly detail?: string;
  readonly data?: unknown;
}

class StructCodedError extends Error implements CodedError {
  override name = 'CodedError';
  constructor(
    readonly code: string,
    message: string,
    readonly detail?: string,
    readonly data?: unknown,
    options?: { cause?: unknown },
  ) {
    super(redactText(message), options);
  }
}

/** A coded error with its message; `detail` and `data` when there are, the original as `cause`. */
export function codedError(
  code: string,
  message: string,
  detail?: string,
  cause?: unknown,
  data?: unknown,
): CodedError {
  return new StructCodedError(code, message, detail, data, cause === undefined ? undefined : { cause });
}

export function isCodedError(e: unknown): e is CodedError {
  return e instanceof Error && typeof (e as Partial<CodedError>).code === 'string';
}
