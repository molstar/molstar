/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A command's key as a view shows it (plugin › Keys): what the keymap has now, so a key changed in Help shows changed.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import type { StructPlugin } from '@molstar/struct-plugin';
import type { KeyChord } from '@molstar/ui/keys/keys';

/** The key of the command `id` now; undefined without one, or while the command is not composed. */
export function commandKey(plugin: StructPlugin, id: string): ReadonlyState<KeyChord | undefined> {
  const { commands } = plugin;
  return derive([commands.keymap.layers, commands.commands], () => {
    const c = commands.registered(id);
    return c && commands.shortcut(c);
  });
}
