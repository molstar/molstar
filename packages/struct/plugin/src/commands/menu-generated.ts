/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated commands (plugin › Commands › Generated; F-CMD-11): commands made on demand from what is loaded (per
// chain, entity, query), ids `<base>.<kind>.<key>` (`selection.set.chain.A`), through `@molstar/ui`'s lazy commands
// (commands §4.2): made on the first read after what they come from changed, never at each change. A part declares its
// prefixes statically (`StructFeature.generated`, a lazy stub's too), so a key, a binding or an override naming a
// generated id is accepted before anything is loaded, before `init`, before a lazy part loads (EC-10); an override of
// one applies when it is made; an id a source makes outside its owner's prefixes is left out.

import type { LazyRegistration } from '@molstar/ui/commands/registry';
import type { CommandDefinition, CommandGroup } from '@molstar/ui/commands/types';
import type { StructCommandManager } from './table.js';
import type { StructCommand, StructCommandContext } from './types.js';

/** A declared prefix: `<base>.<kind>` (`selection.set.chain`), and the shape of a key under it (`[A-Za-z0-9]+`). */
export interface GeneratedPrefix {
  readonly prefix: string;
  /** What a key may be: an id whose key does not match is no command (EC-390 reports a key to it). Any, when absent. */
  readonly key?: RegExp;
}

/** A part's generated commands (`ctx.generated.register`): made under the prefixes its part declared. */
export interface GeneratedCommands {
  /** The commands now, from what is loaded; `undefined` keeps what was made last (nothing they list changed). */
  make(): readonly StructCommand[] | undefined;
  /** The groups they browse in (shown from `groupMin` commands, as the parts' groups). */
  readonly groups?: readonly CommandGroup[];
}

/** What the plugin gives a part (`ctx.generated`): `register` returns the lazy registration (`stale()` it on change). */
export interface GeneratedRegistry {
  register(source: GeneratedCommands): LazyRegistration;
  /** Whether `id` is one a declared prefix's owner can make (its key's shape checked; made or not). */
  accepts(id: string): boolean;
}

/** Whether `id` is `<prefix>.<key>` with a key of the declared shape. */
export function isGeneratedId(prefixes: Iterable<GeneratedPrefix | string>, id: string): boolean {
  for (const d of prefixes) {
    const p = typeof d === 'string' ? d : d.prefix;
    if (id.length <= p.length + 1 || !id.startsWith(p) || id[p.length] !== '.') continue;
    const key = typeof d === 'string' ? undefined : d.key;
    if (!key || key.test(id.slice(p.length + 1))) return true;
  }
  return false;
}

/** The generated sources of one plugin: the declared prefixes by owner, the registered sources' groups. */
export class Generated {
  readonly #owners = new Map<string, GeneratedPrefix[]>();
  readonly #all: GeneratedPrefix[] = [];
  readonly #groups = new Map<object, readonly CommandGroup[]>();
  readonly #manager: StructCommandManager;
  readonly #define: (command: StructCommand, owner: string) => CommandDefinition<StructCommandContext> | undefined;
  readonly #groupsChanged: () => void;

  /**
   * `define` makes an owner's command the manager's (its override applied; `undefined`: an override removed it);
   * `groupsChanged` is told when a source's groups come or go.
   */
  constructor(
    manager: StructCommandManager,
    define: (command: StructCommand, owner: string) => CommandDefinition<StructCommandContext> | undefined,
    groupsChanged: () => void,
  ) {
    this.#manager = manager;
    this.#define = define;
    this.#groupsChanged = groupsChanged;
  }

  /** An owner's declared prefixes (a part's `generated`, a lazy stub's). */
  declare(owner: string, prefixes: readonly GeneratedPrefix[] | undefined): void {
    if (!prefixes?.length) return;
    let own = this.#owners.get(owner);
    if (!own) this.#owners.set(owner, (own = []));
    own.push(...prefixes);
    this.#all.push(...prefixes);
  }

  /** The owners and their prefixes. */
  get declared(): ReadonlyMap<string, readonly GeneratedPrefix[]> {
    return this.#owners;
  }

  /** Whether `id` is a generated one, made or not. */
  accepts(id: string): boolean {
    return isGeneratedId(this.#all, id);
  }

  /** Whether `owner` declared a prefix `id` is under: an override of it (`<owner>.command.<id>`) is accepted. */
  owns(owner: string, id: string): boolean {
    return isGeneratedId(this.#owners.get(owner) ?? [], id);
  }

  /** The registered sources' groups, in order. */
  get groups(): readonly CommandGroup[] {
    return [...this.#groups.values()].flat();
  }

  register(source: GeneratedCommands, owner: string): LazyRegistration {
    const token = {};
    if (source.groups?.length) {
      this.#groups.set(token, source.groups);
      this.#groupsChanged();
    }
    const lazy = this.#manager.registerLazy({
      make: () => {
        const made = source.make();
        if (!made) return undefined;
        const commands: CommandDefinition<StructCommandContext>[] = [];
        for (const c of made) {
          if (!this.owns(owner, c.id)) continue;
          const def = this.#define(c, owner);
          if (def) commands.push(def);
        }
        return { commands, groups: [] };
      },
    });
    return {
      stale: () => lazy.stale(),
      dispose: () => {
        lazy.dispose();
        if (this.#groups.delete(token)) this.#groupsChanged();
      },
    };
  }
}
