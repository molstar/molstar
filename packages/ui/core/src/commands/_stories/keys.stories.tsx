/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Note, page, story, ThemePair } from '../../_stories/support.js';
import { ContextsView, keysDemo, LadderView } from './keys-demo.js';

// Key contexts and the Escape ladder (commands §6.2, §6.6; shell §4), over the real command manager: two contexts
// sharing Space, a command that yields, Help's one row per key, and a ladder of three rungs.

const meta: Meta = { title: 'Commands/Keys' };
export default meta;

/**
 * Contexts (commands §6.2). Turn Recording and Editing on and off; focus the pad and press Space, ← or →. With no
 * context Space plays; with Recording on it marks the take; with both on, the last turned on wins. Recording's → without
 * a take is refused (nothing runs, the key left); its ← yields to the global Previous item. ↑ held runs again at
 * each repeat, one run at a time; every other key held runs once. Help lists Space once, each
 * context's command under it, and the contexts' captions.
 */
export const Contexts: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <Note>One key: the active contexts first (the last entered first), then global.</Note>
        <ThemePair>{() => <ContextsView demo={keysDemo()} />}</ThemePair>
      </div>
    )),
};

/**
 * The Escape ladder (shell §4). Turn rungs on and press Escape with the focus in the box: each press runs the first
 * active rung and lights it. Open the menu: its Escape comes first. Type in the search: Escape empties it first.
 */
export const Ladder: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <ThemePair>{() => <LadderView />}</ThemePair>
      </div>
    )),
};
