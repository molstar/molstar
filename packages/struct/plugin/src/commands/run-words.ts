/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// How a run's answer, its error and its step are said (plugin › Commands › Runner; plugin › History, Step labels).

import { isCodedError } from '../reporting/errors.js';
import { redactText } from '../security/text.js';
import type { TargetInput } from '../selection/types.js';
import { isWhereData } from '../selection/where-words.js';
import { nodeWords, targetWords } from './target-words.js';
import type { StructCommandContext } from './types.js';

/** An error as it is said: an engine's or a server's words may name a whole address (plugin › Security › Redaction). */
export function inWords(e: unknown): unknown {
  if (!(e instanceof Error) || isCodedError(e)) return e;
  const message = redactText(e.message);
  return message === e.message ? e : Object.assign(new Error(message, { cause: e }), { name: e.name });
}

/** "Read again: 1cbs.cif, 1crn.cif and 2 more". */
export function readAgainWords(names: readonly string[]) {
  const more = names.length > 3 ? ` and ${names.length - 3} more` : '';
  return `Read again: ${names.slice(0, 3).join(', ')}${more}`;
}

/**
 * A run's `target` argument when it is text ("chain A", "ligand"; a node by its name) or a place as data ("ARG 45 of
 * chain A"): a step's target by default.
 */
export function textTarget(args: object, ctx: StructCommandContext): string | undefined {
  const t = (args as { target?: TargetInput }).target;
  return (typeof t === 'string' && t) || isWhereData(t) ? targetWords(t, nodeWords(ctx.models.scene)) : undefined;
}
