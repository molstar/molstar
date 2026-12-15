/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The command menu's groups (plugin › Commands › Menu): the composed parts' groups, registered with the manager as a
// lazy contribution (`@molstar/ui` commands §4.2) that keeps a group only while it holds at least `min` commands at any
// depth; a smaller group's commands are browsed where an ungrouped command is. Made again when the commands change
// (a generated command made, a part's commands gone), on the next read, never per change. A group with a shared
// argument always stays: its argument needs it. A make that would show the groups it shows already publishes nothing,
// and a change of the commands stales it only when the shown groups move: its own publish is a change of the commands,
// so either would make it again in a microtask, for ever, while the lists are wanted.

import { isListed } from '@molstar/ui/commands/query';
import type { CommandGroup } from '@molstar/ui/commands/types';
import type { StructCommandManager } from './table.js';

/** `viewerSpec.menu.groupMin`'s default: a group of one or two commands is a detour. */
export const DefaultGroupMin = 3;

export class MenuGroups {
  readonly #manager: StructCommandManager;
  #groups: readonly CommandGroup[] = [];
  #min = DefaultGroupMin;
  readonly #lazy;
  readonly #unlisten: () => void;
  /** The groups registered by the last make that succeeded; none before the first. */
  #made: readonly CommandGroup[] | undefined;
  /** The groups the last make gave, until they are seen registered (a registration that threw never is). */
  #pending: readonly CommandGroup[] | undefined;

  constructor(manager: StructCommandManager) {
    this.#manager = manager;
    this.#lazy = manager.registerLazy({
      make: () => {
        this.#confirm();
        const groups = this.shown();
        if (this.#made && same(groups, this.#made)) return undefined;
        this.#pending = groups;
        return { commands: [], groups };
      },
    });
    this.#unlisten = manager.commands.listen(() => {
      this.#confirm();
      if (!this.#made || !same(this.shown(), this.#made)) this.#lazy.stale();
    });
  }

  /** The pending groups made the registered ones once the manager holds every one of them. */
  #confirm(): void {
    const pending = this.#pending;
    if (!pending) return;
    const registered = new Set(this.#manager.groups.value);
    if (!pending.every((g) => registered.has(g))) return;
    this.#made = pending;
    this.#pending = undefined;
  }

  /** The composed groups (every part's, in order); an id twice throws, as the manager's `registerGroups` does. */
  set(groups: readonly CommandGroup[]): void {
    const ids = new Set<string>();
    for (const g of groups) {
      if (ids.has(g.id)) throw new Error(`Command group '${g.id}' is already registered.`);
      ids.add(g.id);
    }
    this.#groups = groups;
    this.#lazy.stale();
  }

  /** The least commands a group holds to be shown (the viewer's `menu.groupMin`); 0 shows every group. */
  get min(): number {
    return this.#min;
  }

  setMin(min: number): void {
    if (min === this.#min) return;
    this.#min = min;
    this.#lazy.stale();
  }

  /** The groups shown now: each holding at least `min` commands the menu lists at any depth, or a shared argument. */
  shown(): CommandGroup[] {
    const groups = this.#groups;
    if (this.#min <= 1) return [...groups];
    const byId = new Map(groups.map((g) => [g.id, g]));
    const counts = new Map<string, number>();
    for (const c of this.#manager.commands.value) {
      if (!isListed(c)) continue;
      // up the parents, once each (a cycle stops at the first group seen again)
      const seen = new Set<string>();
      for (let g = c.group === undefined ? undefined : byId.get(c.group); g && !seen.has(g.id); ) {
        seen.add(g.id);
        counts.set(g.id, (counts.get(g.id) ?? 0) + 1);
        g = g.parent === undefined ? undefined : byId.get(g.parent);
      }
    }
    return groups.filter((g) => g.shared || (counts.get(g.id) ?? 0) >= this.#min);
  }

  dispose(): void {
    this.#unlisten();
    this.#lazy.dispose();
  }
}

/** The same groups, in the same order. */
function same(a: readonly CommandGroup[], b: readonly CommandGroup[]): boolean {
  return a.length === b.length && a.every((g, i) => g === b[i]);
}
