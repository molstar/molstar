/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Note, page, story, ThemePair } from '../../../support.js';
import { ContextKeys } from './contexts-model.js';
import { EscapeLadder } from './ladder-model.js';
import { ContextsDemo, HelpDemo, LadderDemo } from './keys-views.js';

// Mocks of the keys draft (K1 contexts, K2 the Escape ladder), played at gate 0b; the built behaviour replaces them.

const meta: Meta = { title: 'Design/Mocks/Keys' };
export default meta;

/**
 * Contexts (K1). Turn Recording and Editing on and off, and the checks (take has frames, item picked); focus the pad
 * and press Space, the arrows (L clears the log). Try: with no context Space plays; with Recording on Space marks the
 * take; with both on, the last turned on wins. A context's arrow whose check fails is refused (a "blocked" line, the
 * global command does not run), except Recording's left arrow, which yields to the global one.
 */
export const Contexts: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <Note>One key, the active contexts first (the last entered first), then global.</Note>
        <ThemePair>{() => <ContextsDemo keys={new ContextKeys()} />}</ThemePair>
      </div>
    )),
};

/**
 * Help (K1). Help lists Space once with the global command and each context's command, and the contexts' captions;
 * the keys no context has are the commands' own list below. Try: read the Space row ("Play · in Recording: ...").
 */
export const Help: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <ThemePair>{() => <HelpDemo keys={new ContextKeys()} />}</ThemePair>
      </div>
    )),
};

/**
 * The Escape ladder (K2). Turn rungs on (a draft, a tool, a selection) and press Escape with the focus in the box: each
 * runs the first active rung and lights it. Open the menu: its Escape comes first (the rung waits). Type in the field:
 * Escape empties it first (the ladder waits); with it empty the ladder runs.
 */
export const Ladder: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <ThemePair>
          {() => (
            <LadderDemo
              ladder={
                new EscapeLadder([
                  { id: 'draft', title: 'Draft' },
                  { id: 'tool', title: 'Tool' },
                  { id: 'selection', title: 'Selection' },
                ])
              }
            />
          )}
        </ThemePair>
      </div>
    )),
};
