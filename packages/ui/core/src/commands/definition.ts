/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a command's definition says of it now: its effect and title, whether it says what it takes, and why it cannot run.

import type { ReadonlyState } from '@molstar/core/reactive';
import { errorMessage } from './invocation-model.js';
import type { CommandArgs, CommandDefinition } from './types.js';
import { refusalOf } from './validate.js';

export const effectOf = <Ctx>(c: CommandDefinition<Ctx>) => c.effect ?? 'commit';
export const titleOf = <Ctx>(c: CommandDefinition<Ctx>) => c.title.replace(/…$/, '');

/** Whether the definition says what the command takes: not a stub without `params` (commands §4.2.1). */
export const saysAll = (c: CommandDefinition<any>) => !c.load || !!c.params;

/** Why the command cannot run now (its `when`'s message, or the error it threw), if it cannot; with `given`, if any. */
export function blockedNow<Ctx>(
  command: CommandDefinition<Ctx>,
  context: ReadonlyState<Ctx>,
  given?: CommandArgs,
): string | undefined {
  // `refusalNow`'s message without its object: every keydown on a bound key asks (commands §6.1, allocates nothing)
  try {
    const answer = command.when?.(context.value, given);
    return answer === true || !answer ? undefined : typeof answer === 'string' ? answer : answer.message;
  } catch (e) {
    return errorMessage(e);
  }
}

/** Its `when`'s refusal with its `detail` (commands §4.6), or the error it threw. */
export function refusalNow<Ctx>(
  command: CommandDefinition<Ctx>,
  context: ReadonlyState<Ctx>,
  given?: CommandArgs,
): ReturnType<typeof refusalOf> {
  try {
    return refusalOf(command.when?.(context.value, given));
  } catch (e) {
    return { message: errorMessage(e) };
  }
}
