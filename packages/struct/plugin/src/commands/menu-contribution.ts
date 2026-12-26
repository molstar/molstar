/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A part's command menu contributions (plugin › Commands › Menu), types only: what `StructFeature.menu` declares.

import type { CommandFormat, CommandMenuItem, CommandMenuPrefix } from '@molstar/ui/commands/types';
import type { StructPluginConfig } from '../config.js';
import type { StructCommandManager } from './table.js';
import type { StructCommandContext } from './types.js';

/** What a part's prefixes and rows are made with: the context commands run in, the commands and the configuration. */
export interface StructMenuContext extends StructCommandContext {
  readonly commands: StructCommandManager;
  readonly config: StructPluginConfig;
}

/** What a part's rows of a text are made with. */
export interface StructRowsContext extends StructMenuContext {
  /** Some of its rows could not be made (`struct.menu.rows-failed`), said once; the others are shown. */
  failed(error: unknown): void;
}

/** A part's command menu contributions (`StructFeature.menu`): DOM-free, the viewer draws them. */
export interface StructMenuContribution {
  /** Field formats by name (a command's `fields[param].format`): checked by `run`, completed by the sentence. */
  readonly formats?: Readonly<Record<string, CommandFormat<StructCommandContext>>>;
  /** Prefixes that turn the menu into another list (`@` a scene node, a dialect's word); the first part's char wins. */
  prefixes?(ctx: StructMenuContext): readonly CommandMenuPrefix[];
  /**
   * The rows of a plain text that is itself something to act on (an entry's id: "Load 1CBS from PDB"), first in the
   * menu; none for any other text. Asked at every keystroke: it answers by the text alone, and asks nothing.
   */
  rowsOf?(text: string, ctx: StructRowsContext): readonly CommandMenuItem[];
}
