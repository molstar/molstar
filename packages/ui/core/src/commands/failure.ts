/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A run that failed, as its outcome says it (commands §4.6).

import { errorMessage } from './invocation-model.js';
import type { RunOutcome } from './types.js';

export type Failure = Extract<RunOutcome, { ok: false }>;

export const aborted: Failure = { ok: false, code: 'aborted', message: 'Aborted.' };

/** A run's throw as a failure: its message, its `code` and `data`, and its `hint` and `field` when it carries them. */
export function failure(e: unknown): Failure {
  const coded = e as { code?: unknown; data?: unknown; hint?: unknown; field?: unknown } | undefined;
  const detail =
    typeof coded?.code === 'string'
      ? { detail: { code: coded.code, ...(coded.data !== undefined ? { data: coded.data } : {}) } }
      : {};
  return {
    ok: false,
    code: 'failed',
    message: errorMessage(e),
    ...detail,
    ...(typeof coded?.hint === 'string' ? { hint: coded.hint } : {}),
    ...(typeof coded?.field === 'string' ? { field: coded.field } : {}),
  };
}
