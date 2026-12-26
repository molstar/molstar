/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Lazy commands (plugin › Commands › Lazy): `@molstar/ui`'s lazy runs (commands §4.2.1) over `StructCommand`, failing
// with the plugin's codes. Why: a minimal feature's commands that the minimal spec rarely runs cost the bundle their
// definitions only.

import {
  type CommandRuns as UiCommandRuns,
  type CommandStub as UiCommandStub,
  type LazyRunFailure,
  lazyRuns,
} from '@molstar/ui/commands/lazy-runs';
import { loadModule } from '@molstar/core/util/load-module';
import { goneData } from '../load/made.js';
import { codeMessage } from '../reporting/codes.js';
import { codedError } from '../reporting/errors.js';
import type { StructCommand } from './types.js';

/** A command without its run: the definition, all of it, in the feature. */
export type CommandStub = UiCommandStub<StructCommand>;

/** What a chunk gives: each stub's run by its id. */
export type CommandRuns = UiCommandRuns<StructCommand>;

/** A failure as the plugin's code: a load or a missing run `struct.data.chunk-failed`, the plugin gone `disposed`. */
function structError(failure: LazyRunFailure, info: { readonly id: string; readonly cause?: unknown }): Error {
  if (failure === 'disposed') return codedError('struct.plugin.disposed', codeMessage('struct.plugin.disposed'));
  const code = 'struct.data.chunk-failed';
  // `make-failed` too: the chunk's code could not give its runs
  const message =
    failure === 'missing-run'
      ? `it has no run for '${info.id}'`
      : info.cause instanceof Error
        ? info.cause.message
        : String(info.cause);
  return codedError(code, codeMessage(code, { message }), undefined, info.cause, goneData(info.cause));
}

/**
 * The stubs with a run each: `load` fetches the chunk once (tried again after a failure), `make` its runs, only while
 * `alive` (a plugin disposed during the load makes nothing over its gone models: `struct.plugin.disposed`). An id the
 * chunk lacks is `struct.data.chunk-failed`.
 */
export function lazyCommands<M>(
  stubs: readonly CommandStub[],
  load: () => Promise<M>,
  make: (chunk: M) => CommandRuns,
  alive: () => boolean = () => true,
): StructCommand[] {
  return lazyRuns<StructCommand, M>(stubs, () => loadModule(load), make, { alive, error: structError });
}
