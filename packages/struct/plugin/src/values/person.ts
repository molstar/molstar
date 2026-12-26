/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { TxSent } from '@molstar/ui/commands/transactions';
import type { StructFeatureContext } from '../spec.js';

/** The commands as a person's press runs them (plugin › Values): the step is theirs to undo, a refusal is told. */
export function personRuns(ctx: Pick<StructFeatureContext, 'commands'>) {
  const { run } = ctx.commands as unknown as { run(id: string, args: object, options: object): Promise<TxSent> };
  return { run: (id: string, args: object, options: object) => run(id, args, { ...options, origin: 'person' }) };
}
