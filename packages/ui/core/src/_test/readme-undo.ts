/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The README's key without the commands, as it stands there (`readme.test.ts`).

import { HistoryShortcuts } from '@molstar/ui/history/history-commands';
import { chordMatches, fieldKeepsChord, isMac } from '@molstar/ui/keys/keys';

/** A page's `keydown`: ⌘Z on macOS, Ctrl+Z elsewhere; a text field keeps its own. */
export const undoKey = (history: { undo(): unknown }) => (e: KeyboardEvent) => {
  if (fieldKeepsChord(e) || !chordMatches(HistoryShortcuts.undo, e, isMac())) return;
  e.preventDefault();
  void history.undo();
};
