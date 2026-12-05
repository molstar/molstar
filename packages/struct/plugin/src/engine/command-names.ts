/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { PluginCommands } from '@molstar/plugin/commands';

let names: Map<string, string> | undefined;

/**
 * The name of an engine command by its id, its path in `PluginCommands` (`State.Update`): what settle names a command
 * in flight by (the engine counts it by id). The map is built once, on first use.
 */
export function engineCommandName(id: string): string | undefined {
  if (!names) {
    names = new Map();
    collect(PluginCommands as unknown as Record<string, unknown>, '', names);
  }
  return names.get(id);
}

function collect(group: Record<string, unknown>, prefix: string, out: Map<string, string>) {
  for (const [key, value] of Object.entries(group)) {
    const path = prefix ? `${prefix}.${key}` : key;
    const id = typeof value === 'function' ? (value as unknown as { id?: unknown }).id : undefined;
    if (typeof id === 'string') {
      out.set(id, path);
    } else if (value && typeof value === 'object') {
      collect(value as Record<string, unknown>, path, out);
    }
  }
}
