/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { story, ThemePair } from '../../_stories/support.js';
import { SlotsDemo } from './slots.js';

const meta: Meta = { title: 'Stage/Slots', parameters: { layout: 'fullscreen' } };
export default meta;

/**
 * The stage's slots (stage §2), each one line.
 *
 * Try: drag the width slider from its widest to its narrowest and back; turn the row slots off and on; hover a cut
 * pill; press "3 more" at the top right, then "Fewer".
 *
 * What should happen: no slot wraps onto a second line or runs under another. As the stage narrows the status is cut
 * first (an ellipsis), beside the corner; with the row slots shown the status takes a line of its own and the first row
 * slot is cut before the second; the lead is cut before the top-right column. The corner pill ("Zoom 100 %") is never
 * cut. A cut pill shows its whole text on hover. The top right stacks two of its five parts and "3 more", which shows
 * all five ("Fewer" takes them back); under 480 px it shows one and "4 more".
 */
export const Slots: StoryObj = {
  render: () => story(() => <ThemePair>{() => <SlotsDemo />}</ThemePair>),
};

/** Narrow: a compact stage (under 480 px), the status on a line of its own. */
export const Narrow: StoryObj = {
  render: () => story(() => <SlotsDemo width={360} />),
};
