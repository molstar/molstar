/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructPlugin } from '@molstar/struct-plugin';

/**
 * Whether a control that opens `view` (at a `section`) leads anywhere here (viewer › Places, Dead controls): the page
 * has a `view.open`, and it has that view with that section. A control for which it does not is not drawn.
 */
export const leadsTo = (plugin: Pick<StructPlugin, 'commands'>, view: string, section?: string): boolean =>
  plugin.commands.offers('view.open', section === undefined ? { view } : { view, section });

/** What the command menu is opened at: a group, or one command. */
export interface MenuAt {
  readonly group?: string;
  readonly command?: string;
}

/** Whether the command menu, where there is one, has something there: as `leadsTo`, for `view.open-commands`. */
export const opensCommands = (plugin: Pick<StructPlugin, 'commands'>, at: MenuAt): boolean =>
  plugin.commands.offers('view.open-commands', { ...at });

/** Whether the plugin has what `at` names: `view.open-commands`'s own `offers`. */
export function hasCommands(plugin: Pick<StructPlugin, 'commands'>, { group, command }: MenuAt): boolean {
  if (command !== undefined) return plugin.commands.get(command) !== undefined;
  if (group === undefined) return true;
  const some = (id: string): boolean => {
    const { groups, commands } = plugin.commands.children(id);
    return commands.length > 0 || groups.some((g) => some(g.id));
  };
  return some(group);
}
