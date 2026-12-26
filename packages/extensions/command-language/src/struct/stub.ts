/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructFormat } from '@molstar/struct-plugin';
import type { Dialect } from '../language/ir.js';

// What the command language declares before its code loads (_spec §11; plugin › Extensions › Lazy): its id, its
// commands with their effects, its script formats, its menu prefixes and its Console tab's id. Small and eager: the
// app's start carries this and nothing else of the extension (`script.run`'s params come with its chunk).

export const CommandLanguageId = 'command-language';
export const CommandLanguageTitle = 'PyMOL, VMD and ChimeraX commands';

/** The Console's rail tab (the viewer part's): `view.open` opens it. */
export const ConsoleTabId = 'command-language.tab.console';

/** A file given with a submission: its name and bytes (a `File` read, or a test's fixture). */
export interface ScriptFile {
  readonly name: string;
  readonly bytes: Uint8Array;
}

/** `script.run`'s arguments: the dialect, the commands, the files they load or include by name. */
export interface ScriptRunArgs {
  readonly dialect: Dialect;
  readonly source: string;
  readonly files?: readonly ScriptFile[];
  /** Where a file not among them is read: the page's address (`load model.pdb` is beside it). None: it is no file. */
  readonly folder?: string;
  /** False: the images made are answered, not downloaded too. */
  readonly download?: boolean;
}

/** The script formats (the load option): a file of one opens the Console with it in the composer, runs nothing. */
export const ScriptFormats: readonly StructFormat[] = [
  {
    id: 'pymol-script',
    label: 'PyMOL script',
    category: 'script',
    extensions: ['pml'],
    binary: false,
    command: 'script.open',
  },
  {
    id: 'vmd-script',
    label: 'VMD script',
    category: 'script',
    extensions: ['tcl', 'vmd'],
    binary: false,
    command: 'script.open',
  },
  {
    id: 'chimerax-script',
    label: 'ChimeraX script',
    category: 'script',
    extensions: ['cxc'],
    binary: false,
    command: 'script.open',
  },
];
