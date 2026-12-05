/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { story, ThemePair } from '../../../support.js';
import { SlotsMock } from './slots.js';

const meta: Meta = { title: 'Design/Mocks/Shell/Slots', parameters: { layout: 'fullscreen' } };
export default meta;

/**
 * The stage's chrome slots (shell draft D6), on the real Stage, each filled with long words.
 *
 * Try: drag the width slider down slowly; hover a cut slot; turn the row slots off and on. Press "3 more", then "Fewer"
 * in the top-right corner stack.
 *
 * What should happen: each slot stays one line and yields by cutting (an ellipsis), never by wrapping or overlapping;
 * hovering shows its whole text. The order of yielding: the status first, then the lead, then the row slots; the corner
 * ("Zoom 100 %") and the chip ("Editing · Done") never cut ("cut" readout). The corner stack shows two of its five parts
 * and "3 more"; "3 more" shows all five and "Fewer" folds them back (one shown while compact).
 */
export const Slots: StoryObj = {
  render: () =>
    story(() => (
      <div style="padding: 12px;">
        <ThemePair>{() => <SlotsMock />}</ThemePair>
      </div>
    )),
};
