/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Lazy commands (plugin › Commands › Lazy): a feature keeps each command's stub (its id, title, effect, params and
// the cheap checks) and its code in a chunk loaded at the first run. Why: a minimal feature's commands that the
// minimal spec rarely runs cost the bundle their stubs only.

import { lazyChunk } from '../load/made.js';
import type { StructCommand } from './types.js';

/** A command without its run: what stays in the feature. */
export type CommandStub = Omit<StructCommand, 'run'>;

/** The stubs with a run each that loads `load`'s commands once and runs the one of its id. */
export function lazyCommands(
  stubs: readonly CommandStub[],
  load: () => Promise<readonly StructCommand[]>,
): StructCommand[] {
  const chunk = lazyChunk(async () => new Map((await load()).map((c) => [c.id, c])));
  return stubs.map((s) => ({ ...s, run: async (a, c, signal, o) => (await chunk()).get(s.id)!.run(a, c, signal, o) }));
}
