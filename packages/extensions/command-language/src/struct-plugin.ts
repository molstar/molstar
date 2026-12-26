/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { LazyStructExtension } from '@molstar/struct-plugin';
import { CommandLanguageId, CommandLanguageTitle, ScriptFormats } from './struct/stub.js';

// The command language's Struct* plugin part (_spec §11; extensions' two entries): a lazy extension. Its stub declares
// `script.run` (its effect; its params' shape and check come with the chunk), `script.open` and
// `script.names`, the script formats (`.pml`, `.tcl`, `.vmd`, `.cxc`: listed lazy, a file of one loads it), and the menu's
// `pymol `, `vmd `, `chimerax ` and `!` (typing one loads it); the dialects, the host and the console's model are its chunk.

export const CommandLanguage: LazyStructExtension = {
  id: CommandLanguageId,
  title: CommandLanguageTitle,
  stub: {
    commands: [
      {
        id: 'script.run',
        title: 'Run PyMOL, VMD or ChimeraX commands',
        category: 'Commands',
        // its params come with the chunk (the app's start carries no shape): the menu's prefixes type it before then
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
      { char: 'chimerax ', title: 'ChimeraX command', placeholder: 'A ChimeraX command' },
      {
        char: '!',
        title: 'Command in the default dialect',
        placeholder: 'A command in your default dialect',
      },
    ],
  },
  load: () => import('./struct/plugin.js').then((m) => m.CommandLanguageLoaded),
};

export { CommandLanguageId, ConsoleTabId, type ScriptFile, type ScriptRunArgs } from './struct/stub.js';
