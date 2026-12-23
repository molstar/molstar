/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A command as an action (commands §7, action §2): what a button, a menu's row or a status action that names a command
// shows of it, now or followed while it is shown. DOM-free.

import { isState, listen, type ReadonlyState } from '@molstar/core/reactive';
import type { ActionNow, CommandAction, Live } from '../components/action/action.js';
import type { CommandManager } from './manager.js';
import { followOn } from './toggle.js';
import type { CommandDefinition } from './types.js';

const valueOf = <T>(v: Live<T>): T => (isState(v) ? (v.value as T) : (v as T));

/** The command's title, icon, key now, state and reason, under what the action gives; a press is the manager's. */
export function actionOf<Ctx>(
  manager: CommandManager<Ctx>,
  command: CommandDefinition<Ctx>,
  action: CommandAction,
): ActionNow {
  const { values } = action;
  const icon = valueOf(action.icon) ?? command.icon;
  const keys = manager.shortcut(command);
  const reason = manager.blocked(command, values);
  const on = manager.on(command, values);
  return {
    label: valueOf(action.label) ?? command.title,
    ...(icon ? { icon } : {}),
    ...(keys ? { keys } : {}),
    ...(reason ? { reason } : {}),
    ...(on === undefined ? {} : { on }),
    run: () => manager.press(command.id, values),
  };
}

/**
 * Tells `fn` the action now and after each change: the command registered or gone, the context and what its `when` reads
 * besides (`whenChanged`), the keymap, what it turns (§2.6), the action's own label or icon. Until the returned function
 * is called; a command made when wanted is wanted meanwhile (§4.2) and never made in here.
 */
export function followAction<Ctx>(
  manager: CommandManager<Ctx>,
  action: CommandAction,
  fn: (now: ActionNow | undefined) => void,
): () => void {
  const release = manager.want();
  let command: CommandDefinition<Ctx> | undefined;
  let offOn = () => {};
  let offWhen = () => {};
  const tell = () => fn(command && actionOf(manager, command, action));
  const bind = () => {
    const next = manager.registered(action.command);
    if (next === command) return;
    offOn();
    offWhen();
    command = next;
    offOn = next ? followOn(next, manager.context, action.values, tell) : () => {};
    offWhen = next?.whenChanged ? listen(next.whenChanged, tell) : () => {};
    tell();
  };
  bind();
  const offs = [
    listen(manager.commands, bind),
    listen(manager.context, tell),
    listen(manager.keymap.layers, tell),
    ...[action.label, action.icon].flatMap((v) => (isState(v) ? [listen(v as ReadonlyState<unknown>, tell)] : [])),
  ];
  return () => {
    for (const off of offs) off();
    offOn();
    offWhen();
    release();
  };
}
