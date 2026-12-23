/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A toggle's state (commands §2.6): read now (a listing, a program), or followed while it is shown (a row, a button).
// DOM-free.

import { isState, listen, type ReadonlyState } from '@molstar/core/reactive';
import type { CommandArgs, CommandDefinition } from './types.js';

type On = ReadonlyState<boolean | undefined> | boolean | undefined;

/** What its `on` gives for these values, a state as it is; none for a command that has none, or whose `on` threw. */
function read<Ctx>(command: CommandDefinition<Ctx>, ctx: Ctx, given?: CommandArgs): On {
  try {
    return command.on?.(ctx, given);
  } catch {
    return undefined;
  }
}

function valueOf(on: On): boolean | undefined {
  try {
    return isState(on) ? (on.value as boolean | undefined) : on;
  } catch {
    return undefined;
  }
}

/** Whether what the command turns is on now; undefined for a command that has no state, or whose `on` threw. */
export function isOn<Ctx>(command: CommandDefinition<Ctx>, ctx: Ctx, given?: CommandArgs): boolean | undefined {
  return valueOf(read(command, ctx, given));
}

/**
 * Tells `fn` whether it is on after each change that may turn it: of the context, and of the state its `on` gave.
 * Until the returned function is called; nothing is followed for a command without `on`.
 */
export function followOn<Ctx>(
  command: CommandDefinition<Ctx>,
  context: ReadonlyState<Ctx>,
  given: CommandArgs | undefined,
  fn: (on: boolean | undefined) => void,
): () => void {
  if (!command.on) return () => {};
  let state: On;
  let stop: (() => void) | undefined;
  const follow = () => {
    const next = read(command, context.value, given);
    if (next === state) return;
    stop?.();
    state = next;
    stop = isState(next) ? listen(next, () => fn(valueOf(next))) : undefined;
  };
  follow();
  const off = listen(context, () => {
    follow();
    fn(valueOf(state));
  });
  return () => {
    off();
    stop?.();
  };
}
