/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A part's command menu contributions (plugin › Commands › Menu), types only: what `StructFeature.menu` declares.

import type { CommandFormat, CommandMenuPrefix } from '@molstar/ui/commands/types';
import type { StructCommandManager } from './table.js';
import type { StructCommandContext } from './types.js';

/** What a part's prefixes are made with: the context commands run in, and the commands. */
export interface StructMenuContext extends StructCommandContext {
  readonly commands: StructCommandManager;
}

/** A part's command menu contributions (`StructFeature.menu`): DOM-free, the viewer draws them. */
export interface StructMenuContribution {
  /** Field formats by name (a command's `fields[param].format`): checked by `run`, completed by the sentence. */
  readonly formats?: Readonly<Record<string, CommandFormat<StructCommandContext>>>;
  /** Prefixes that turn the menu into another list (`@` a scene node, a dialect's word); the first part's char wins. */
  prefixes?(ctx: StructMenuContext): readonly CommandMenuPrefix[];
}
