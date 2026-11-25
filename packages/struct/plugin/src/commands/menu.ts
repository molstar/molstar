/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The command menu's model (plugin › Commands › Menu), DOM-free and apart from the main entry (a host that draws no
// menu loads none of it): what `@molstar/ui`'s `CommandMenu` is given besides the manager. The manager already holds
// the formats port (`target` and the parts'), the groups (shown from `groupMin` commands) and the generated commands;
// this adds the prefixes (the parts', then the host's: the first char wins, a later one is said once) and the
// commands' own forms by id (the viewer's views, opaque here: one is found only while its command is registered).

import type { CommandMenuPrefix } from '@molstar/ui/commands/types';
import type { StructPlugin, StructPluginInternals } from '../plugin.js';
import { isLazy, type StructFeature } from '../spec.js';
import { codeMessage } from '../reporting/codes.js';
import { DefaultGroupMin } from './menu-groups.js';
import type { StructMenuContext } from './menu-formats.js';
import type { StructCommandManager } from './table.js';

export interface StructMenuOptions<F> {
  /** A group only for this many commands or more (`viewerSpec.menu.groupMin`, 3); 0 every group. */
  readonly groupMin?: number;
  /** The host's prefixes, after the parts'. */
  readonly prefixes?: readonly CommandMenuPrefix[];
  /** The commands' own forms by command id (`viewerSpec.editors`' by-command entries). */
  readonly forms?: Readonly<Record<string, F>>;
}

export interface StructMenu<F = unknown> {
  readonly commands: StructCommandManager;
  /** The parts' prefixes, then the host's; one char once. */
  readonly prefixes: readonly CommandMenuPrefix[];
  /** A command's own form, while the command is registered (a generated one is made first). */
  formOf(id: string): F | undefined;
  /** The ids that have a form and a registered command now. */
  formIds(): readonly string[];
  /** The groups' minimum back to what it was. */
  dispose(): void;
}

/** The menu's model over a plugin: its prefixes and forms, the manager's groups shown from `groupMin` commands. */
export function createStructMenu<F = unknown>(plugin: StructPlugin, options: StructMenuOptions<F> = {}): StructMenu<F> {
  const internals = plugin as StructPluginInternals;
  const commands = plugin.commands;
  const before = internals.menuGroups.min;
  internals.menuGroups.setMin(options.groupMin ?? DefaultGroupMin);

  const ctx: StructMenuContext = { ...commands.context.value, commands };
  const parts = [...plugin.spec.features, ...(plugin.spec.extensions ?? [])].filter(
    (p): p is StructFeature => !isLazy(p),
  );
  const prefixes: CommandMenuPrefix[] = [];
  const owners = new Map<string, string>();
  const add = (owner: string, list: readonly CommandMenuPrefix[]) => {
    for (const prefix of list) {
      const taken = owners.get(prefix.char);
      if (taken !== undefined) {
        const code = 'struct.menu.prefix-taken';
        internals.log.report({
          code,
          severity: 'warning',
          message: codeMessage(code, { char: prefix.char, owner, by: taken }),
          source: owner,
        });
        continue;
      }
      owners.set(prefix.char, owner);
      prefixes.push(prefix);
    }
  };
  for (const part of parts) {
    if (!part.menu?.prefixes) continue;
    try {
      add(part.id, part.menu.prefixes(ctx));
    } catch (e) {
      const code = 'struct.menu.prefix-failed';
      const message = codeMessage(code, { owner: part.id, message: e instanceof Error ? e.message : String(e) });
      internals.log.report({ code, severity: 'error', message, source: part.id });
    }
  }
  add('host', options.prefixes ?? []);

  const forms = options.forms ?? {};
  return {
    commands,
    prefixes,
    formOf: (id) => (Object.hasOwn(forms, id) && commands.get(id) ? forms[id] : undefined),
    formIds: () => Object.keys(forms).filter((id) => commands.registered(id)),
    dispose: () => internals.menuGroups.setMin(before),
  };
}
