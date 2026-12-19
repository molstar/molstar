/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The selection in every list (tree §1, selection §1, styles §8.5), built: the twin of Design/Mocks/Selection's
// grammar, its parts `@molstar/ui`'s.

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Note, page, story, ThemePair } from '../../../_stories/support.js';
import { SelectionBench } from './selection-bench.js';

const meta: Meta = { title: 'Components/Tree/Selection' };
export default meta;

/**
 * A tree and a list share one selection and one hovered row with a stand-in canvas (light and dark, each its own).
 * The keys are the built grammar's (`ListSelection.fromKey`, the keymap's chords): click selects a row alone, Shift
 * ranges from the anchor over the rows shown, Cmd or Ctrl toggles, Cmd or Ctrl+A takes every shown row, Escape clears
 * and then goes on. Members take the selected fill only, neighbours one block; a file of a selected folder is lit (the
 * hover step); a hover on a shape lights its rows, a hover on a row its shape. Tab into a list rings its last member;
 * a press keeps the cursor on the pressed row, the ring hidden until a key. On the canvas Shift adds and Cmd or Ctrl
 * toggles (it has no order); a press on its empty part clears.
 */
export const SharedSelection: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <Note>
          Click, Shift (a range), Mod (toggle), Mod+A, Escape (clears, then nothing) in either list; hover a shape on
          the canvas.
        </Note>
        <ThemePair children={() => <SelectionBench />} />
      </div>
    )),
};
