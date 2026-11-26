/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Lazy commands (plugin › Commands › Lazy): the feature keeps each command whole but its run (id, title, effect,
// params, `when`, `check`, `needs`: the one definition), and a chunk loaded at the first run gives the runs by id.
// Why: a minimal feature's commands that the minimal spec rarely runs cost the bundle their definitions only.

import { lazyChunk } from '../load/made.js';
import { codeMessage } from '../reporting/codes.js';
import { codedError } from '../reporting/errors.js';
import type { StructCommand } from './types.js';

/** A command without its run: the definition, all of it, in the feature. */
export type CommandStub = Omit<StructCommand, 'run'>;

/** What a chunk gives: each stub's run by its id. */
export type CommandRuns = Readonly<Record<string, StructCommand['run']>>;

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
  const chunk = lazyChunk(load);
  let runs: CommandRuns | undefined;
  const runOf = async (id: string) => {
    const m = await chunk();
    if (!alive()) throw codedError('struct.plugin.disposed', codeMessage('struct.plugin.disposed'));
    runs ??= make(m);
    const run = runs[id];
    if (!run) {
      const code = 'struct.data.chunk-failed';
      throw codedError(code, codeMessage(code, { message: `it has no run for '${id}'` }));
    }
    return run;
  };
  return stubs.map((s) => ({ ...s, run: async (a, c, signal, o) => (await runOf(s.id))(a, c, signal, o) }));
}
