/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { story, ThemePair } from '../../_stories/support.js';
import { LineToolsDemo } from './line-tools.js';
import { ToolbarLineDemo } from './toolbar-line.js';

const meta: Meta = { title: 'Stage/ToolbarLine', parameters: { layout: 'fullscreen' } };
export default meta;

/**
 * The toolbar line (stage §3.2): one line over the content, 8 px in from its top, left and right.
 *
 * Try: pick each tool; hover Text; turn the chip off and on; press Done on the chip; pick Pen, click the canvas and
 * press Escape. Then narrow the stage: drag the width slider, or press `[` (narrower) and `]` (wider) with the focus in
 * the story; open the ⋯, the View menu and, when narrow, the one menu.
 *
 * What should happen: the segments read tools, options, chip, view, left to right, each 36 px high, on one line. The
 * active tool is pressed; Text is greyed and its tooltip gives the reason. The chip shows for any tool but Select and
 * is never cut; Done, or Escape as its Esc says, picks Select (the chip goes). Grid and Snap toggle. As the stage
 * narrows the options' fields go under their ⋯ first, last field first; below 800 px the view's three buttons become
 * one "View" menu; under 480 px the whole line is one menu whose face is the active tool's icon (the tools as a choice,
 * Text greyed, then the options, then the view). Never a second line; the chip is never cut.
 */
export const ToolbarLine: StoryObj = {
  render: () => story(() => <ThemePair>{() => <ToolbarLineDemo />}</ThemePair>),
};

/**
 * Idle hide (`idleHideMs`: 3 s here; off by default).
 *
 * Try: rest the pointer outside the stage for a few seconds; then move it over the stage. Tab into the line while it is
 * hidden.
 *
 * What should happen: about 3 s after the last move or key over the stage, the segments fade out and take no pointer
 * (a click there reaches the canvas). Any move over the stage, a key, or the focus in the line brings them back at once.
 * With reduced motion on, they never hide.
 */
export const IdleHide: StoryObj = {
  render: () => story(() => <ToolbarLineDemo idleHideMs={3000} />),
};

/**
 * A tool with a menu, a path where nothing is selected, and tools by drags.
 *
 * Try: rest the pointer on Select and pick another level; turn Level in words on and pick again; press a step of the
 * path; with Select, drag the canvas and click shapes. Pick Draw and drag; press Shift in mid drag; press Escape in mid
 * drag, then again; change its mode on the chip; hold Space and drag. Pick Erase and drag over shapes. Narrow the stage
 * to its least and open its menus.
 *
 * What should happen: the level is on Select's corner, its button as square as its neighbors; picking Draw brings its chip
 * after the path and moves no tool; the path and the selection are in one place. While Draw or Erase is on, a drag is the
 * tool's and the canvas does not move; Space gives it back (tapped, the count above goes up by one); the first Escape
 * cancels the drag and leaves nothing, the next ends the tool, the selection kept.
 */
export const Tools: StoryObj = {
  render: () => story(() => <LineToolsDemo />),
};
