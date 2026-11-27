/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { LazyStructExtension } from '@molstar/struct-plugin';
import { CommandLanguageId, CommandLanguageTitle, ScriptFormats, ScriptRunParams } from './struct/stub.js';

// The command language's Struct* plugin part (_spec §11; extensions' two entries): a lazy extension. Its stub declares
// `script.run` (its params' shape and effect: the menu's form, args checked before the code loads), `script.open` and
// `script.names`, the script formats (`.pml`, `.tcl`, `.vmd`: listed lazy, a file of one loads it), and the menu's
// `pymol `, `vmd ` and `!` (typing one loads it); the dialects, the host and the console's model are its chunk.

export const CommandLanguage: LazyStructExtension = {
  id: CommandLanguageId,
  title: CommandLanguageTitle,
  stub: {
    commands: [
      {
        id: 'script.run',
        title: 'Run PyMOL or VMD commands',
        category: 'Commands',
        params: ScriptRunParams,
        effect: 'commit',
      },
      { id: 'script.open', title: 'Open a script in the console', category: 'Commands', effect: 'view' },
      {
        id: 'script.names',
        title: 'List the objects and named selections of the commands',
        category: 'Commands',
        effect: 'read',
      },
    ],
    formats: ScriptFormats,
    prefixes: [
      { char: 'pymol ', title: 'PyMOL command', placeholder: 'A PyMOL command' },
      { char: 'vmd ', title: 'VMD command', placeholder: 'A VMD command' },
      {
        char: '!',
        title: 'Command in the default dialect',
        placeholder: 'A command in your default dialect (PyMOL or VMD)',
      },
    ],
  },
  load: () => import('./struct/plugin.js').then((m) => m.CommandLanguageLoaded),
};

export { CommandLanguageId, ConsoleTabId, type ScriptFile, type ScriptRunArgs } from './struct/stub.js';
