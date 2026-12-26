/** @jsxImportSource @molstar/ui/dom */
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructViewerExtension } from '@molstar/struct-viewer';
import { chunkView } from '@molstar/struct-viewer/places';
import { CommandLanguageId, ConsoleTabId } from './struct/stub.js';

// The command language's Struct* viewer part (_spec §11.2; extensions' two entries): the Console, a rail tab always
// shown (the conditional rail tab place, no `when`), at the top with the views (the rail's `strip`, after the viewer's
// own: a tool to work with, as they are, never with History, Settings and Help at the foot; narrow, under the compact
// bar's More), named "PyMOL / VMD / ChimeraX console" (what it is: "Console" alone reads as a log). Its view is a chunk, loaded
// at the first open with the plugin part it draws.

/** Loads the Console's chunk (once; a test or a host may load it ahead). */
export const loadConsole = () => import('./struct/console-view.js');

export const CommandLanguageViews: StructViewerExtension = {
  id: CommandLanguageId,
  places: [
    {
      place: 'rail-tab',
      id: ConsoleTabId,
      label: 'PyMOL / VMD / ChimeraX console',
      icon: 'terminal',
      // narrow, under the compact bar's More: the bar keeps the views a person moves between
      compactBar: false,
      fill: true,
      view: chunkView(() => loadConsole().then((m) => m.ConsoleTabView), 'The console'),
    },
  ],
};
