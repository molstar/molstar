/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The keys of a part mounted alone (viewer › Hosts › Panels alone, Keys): heard inside it only, and only those that
// mean something there; every other key is the page's.

import type { StructPlugin } from '@molstar/struct-plugin';
import { chordMatches, fieldKeepsChord, isMac } from '@molstar/ui/keys/keys';
import { asPerson } from './views/run-options.js';

/** Escape with something to clear: with nothing the key is the page's (a dialog around it). */
export function escapeClears(plugin: StructPlugin, e: KeyboardEvent): boolean {
  const { focus, selection } = plugin.models;
  return e.key === 'Escape' && (!!focus?.current.value || !(selection?.summary.value.empty ?? true));
}

/** Undo, redo and Escape inside `root`, till the returned function. */
export function ownKeys(plugin: StructPlugin, root: HTMLElement): () => void {
  const { commands } = plugin;
  const presses = (id: string, e: KeyboardEvent) => {
    const command = commands.get(id);
    return (
      !!command && !commands.blocked(command) && commands.shortcuts(command).some((k) => chordMatches(k, e, isMac()))
    );
  };
  const press = (e: KeyboardEvent) => {
    if (e.defaultPrevented || fieldKeepsChord(e)) return;
    if (!presses('history.undo', e) && !presses('history.redo', e) && !escapeClears(plugin, e)) return;
    if (commands.handleKey(e)) return e.preventDefault();
    // Escape is a key of the feature Keys and its rungs Focus's: with either not composed, the selection alone
    if (e.key !== 'Escape' || (commands.get('focus.escape') && 'keys' in plugin.models)) return;
    e.preventDefault();
    const id = commands.get('focus.escape') ? 'focus.escape' : 'selection.clear';
    void asPerson(plugin)(id);
  };
  root.addEventListener('keydown', press);
  return () => root.removeEventListener('keydown', press);
}
