/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the plugin keeps for the command menu (plugin › Commands › Menu) before a menu model exists: the parts whose
// formats, prefixes and groups the menu reads (the composed ones, then each lazy one as it loads), the formats port's
// slot (filled by the first `createStructMenu`), the groups (all of them registered as they are until a menu model
// shows them from `groupMin`), the minimum's stack. Small on purpose: the formats and the shown groups are the menu
// model's chunk, so a host that draws no menu carries neither.

import type { CommandFormats, CommandGroup } from '@molstar/ui/commands/types';
import { codeMessage } from '../reporting/codes.js';
import { codedError } from '../reporting/errors.js';
import type { StructMenuContribution } from './menu-contribution.js';
import type { StructCommandManager } from './table.js';
import type { StructCommandContext } from './types.js';

export interface MenuPart {
  readonly id: string;
  readonly groups?: readonly CommandGroup[];
  readonly menu?: StructMenuContribution;
}

/** What shows the groups from a minimum: the menu model's `MenuGroups`. */
export interface GroupsShown {
  set(groups: readonly CommandGroup[]): void;
  setMin(min: number): void;
  dispose(): void;
}

export class MenuHost {
  readonly #manager: StructCommandManager;
  readonly #parts: MenuPart[] = [];
  readonly #extraGroups: () => readonly CommandGroup[];
  #formats: CommandFormats<StructCommandContext> | undefined;
  #unregister: (() => void) | undefined;
  #shown: GroupsShown | undefined;
  readonly #mins: { readonly min: number }[] = [];
  /** Raised by each part loaded: a menu model reads its prefixes again. */
  version = 0;
  /** Told each part loaded (a menu model rebuilds its formats). */
  onPart: ((part: MenuPart) => void) | undefined;
  /** The manager's formats port: the menu model's once one exists; none before (each command's `check` holds). */
  readonly formats: CommandFormats<StructCommandContext> = { get: (name) => this.#formats?.get(name) };

  constructor(manager: StructCommandManager, extraGroups: () => readonly CommandGroup[]) {
    this.#manager = manager;
    this.#extraGroups = extraGroups;
  }

  get parts(): readonly MenuPart[] {
    return this.#parts;
  }

  /** The composed parts (creation), or a lazy one that loaded: a format name twice fails it (`struct.compose.duplicate-format`). */
  add(parts: readonly MenuPart[]): void {
    const owners = new Map<string, string>([['target', 'core']]);
    for (const p of this.#parts) for (const name of Object.keys(p.menu?.formats ?? {})) owners.set(name, p.id);
    for (const part of parts)
      for (const name of Object.keys(part.menu?.formats ?? {})) {
        const taken = owners.get(name);
        if (taken !== undefined) {
          const code = 'struct.compose.duplicate-format';
          throw codedError(code, codeMessage(code, { name, a: taken, b: part.id }), undefined, undefined, {
            name,
            owners: [taken, part.id],
          });
        }
        owners.set(name, part.id);
      }
    this.#parts.push(...parts);
    this.version++;
    this.groupsChanged();
    for (const p of parts) this.onPart?.(p);
  }

  /** Every group: the parts', then the generated sources'. */
  groups(): CommandGroup[] {
    return [...this.#parts.flatMap((p) => p.groups ?? []), ...this.#extraGroups()];
  }

  /** The groups changed: registered again as they are, or given to what shows them. */
  groupsChanged(): void {
    if (this.#shown) {
      this.#shown.set(this.groups());
      return;
    }
    this.#unregister?.();
    this.#unregister = this.#manager.registerGroups(this.groups());
  }

  /** The menu model's formats and groups, from its first creation on. */
  install(formats: CommandFormats<StructCommandContext>, shown: GroupsShown): void {
    this.#formats = formats;
    this.#unregister?.();
    this.#unregister = undefined;
    this.#shown = shown;
    shown.set(this.groups());
  }

  get installed(): boolean {
    return !!this.#shown;
  }

  setFormats(formats: CommandFormats<StructCommandContext>): void {
    this.#formats = formats;
  }

  /** A menu model's minimum, until its release; the latest held applies, every group when none is. */
  holdMin(min: number): () => void {
    const hold = { min };
    this.#mins.push(hold);
    this.#shown?.setMin(min);
    return () => {
      const i = this.#mins.indexOf(hold);
      if (i < 0) return;
      this.#mins.splice(i, 1);
      this.#shown?.setMin(this.#mins.at(-1)?.min ?? 0);
    };
  }

  dispose(): void {
    this.#unregister?.();
    this.#shown?.dispose();
  }
}
