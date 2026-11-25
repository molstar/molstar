/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated commands (plugin › Commands › Generated; F-CMD-11): commands made on demand from what is loaded (per
// chain, entity, query), ids `<base>.<kind>.<key>` (`selection.set.chain.A`), through `@molstar/ui`'s lazy commands
// (commands §4.2): made on the first read after what they come from changed, never at each change. A source declares
// its id prefixes up front, so a key, a binding or an override naming a generated id is accepted before anything is
// loaded (EC-10); an override of one applies when it is made.

import type { LazyRegistration } from '@molstar/ui/commands/registry';
import type { CommandDefinition, CommandGroup } from '@molstar/ui/commands/types';
import type { StructCommandManager } from './table.js';
import type { StructCommand, StructCommandContext } from './types.js';

/** A part's generated commands (`ctx.generated.register`). */
export interface GeneratedCommands {
  /** Every id it makes starts with one of these and a dot (`selection.set.chain`): `<base>.<kind>`. */
  readonly prefixes: readonly string[];
  /** The commands now, from what is loaded; `undefined` keeps what was made last (nothing they list changed). */
  make(): readonly StructCommand[] | undefined;
  /** The groups they browse in (shown from `groupMin` commands, as the parts' groups). */
  readonly groups?: readonly CommandGroup[];
}

/** What the plugin gives a part (`ctx.generated`): `register` returns the lazy registration (`stale()` it on change). */
export interface GeneratedRegistry {
  register(source: GeneratedCommands): LazyRegistration;
  /** Whether `id` is under a prefix any part declared (made or not). */
  accepts(id: string): boolean;
}

/** Whether `id` is `<prefix>.<key>` for a declared prefix, with a key. */
export function isGeneratedId(prefixes: Iterable<string>, id: string): boolean {
  for (const p of prefixes) if (id.length > p.length + 1 && id.startsWith(p) && id[p.length] === '.') return true;
  return false;
}

/** The generated sources of one plugin: their prefixes (accepted before anything is made) and groups. */
export class Generated {
  readonly #prefixes = new Set<string>();
  readonly #owners = new Map<string, Set<string>>();
  readonly #groups: CommandGroup[] = [];
  readonly #manager: StructCommandManager;
  readonly #define: (command: StructCommand, owner: string) => CommandDefinition<StructCommandContext> | undefined;
  readonly #groupsChanged: (groups: readonly CommandGroup[]) => void;

  /**
   * `define` makes an owner's command the manager's (its override applied; `undefined`: an override removed it);
   * `groupsChanged` is told every generated group so far.
   */
  constructor(
    manager: StructCommandManager,
    define: (command: StructCommand, owner: string) => CommandDefinition<StructCommandContext> | undefined,
    groupsChanged: (groups: readonly CommandGroup[]) => void,
  ) {
    this.#manager = manager;
    this.#define = define;
    this.#groupsChanged = groupsChanged;
  }

  /** Whether `id` is a generated one, made or not. */
  accepts(id: string): boolean {
    return isGeneratedId(this.#prefixes, id);
  }

  get groups(): readonly CommandGroup[] {
    return this.#groups;
  }

  /** Whether `owner` declared a prefix `id` is under: an override of it (`<owner>.command.<id>`) is accepted. */
  owns(owner: string, id: string): boolean {
    return isGeneratedId(this.#owners.get(owner) ?? [], id);
  }

  register(source: GeneratedCommands, owner: string): LazyRegistration {
    let own = this.#owners.get(owner);
    if (!own) this.#owners.set(owner, (own = new Set()));
    for (const p of source.prefixes) own.add(p);
    for (const p of source.prefixes) this.#prefixes.add(p);
    if (source.groups?.length) {
      this.#groups.push(...source.groups);
      this.#groupsChanged(this.#groups);
    }
    return this.#manager.registerLazy({
      make: () => {
        const made = source.make();
        if (!made) return undefined;
        const commands: CommandDefinition<StructCommandContext>[] = [];
        for (const c of made) {
          const def = this.#define(c, owner);
          if (def) commands.push(def);
        }
        return { commands, groups: [] };
      },
    });
  }
}
