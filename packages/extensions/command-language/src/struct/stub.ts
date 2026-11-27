/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { StructFormat } from '@molstar/struct-plugin';
import type { Dialect } from '../language/ir.js';

// What the command language declares before its code loads (_spec §11; plugin › Extensions › Lazy): its id, its
// commands with their params' shapes and effects, its script formats, its menu prefixes and its Console tab's id. Small
// and eager: the app's start carries this and nothing else of the extension.

export const CommandLanguageId = 'command-language';
export const CommandLanguageTitle = 'PyMOL and VMD commands';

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
}

export const ScriptRunParams = () => ({
  dialect: PD.Select<Dialect>('pymol', [
    ['pymol', 'PyMOL'],
    ['vmd', 'VMD'],
  ]),
  source: PD.Text('', { description: 'The commands: one a line, or separated by ; (help lists them)' }),
  files: PD.Value<readonly ScriptFile[]>([], {
    isHidden: true,
    description: 'Files the commands load or run by name (load model.pdb, @style.pml)',
  }),
});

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
];
