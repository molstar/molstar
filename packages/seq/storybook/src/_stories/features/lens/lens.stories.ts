/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { LettersPicture, OwnValues } from './compose.js';
import { lensStory } from './lens-page.js';

// A lens: a smaller viewer over another's data, on the place pointed at, placed by the application (the viewer's _spec
// "Models", Lenses; "Hover card", A lens). Seq* makes none by itself.

const meta: Meta = { title: 'Features/Lens', parameters: { layout: 'fullscreen' } };
export default meta;

const Pinned =
  'P pins it where it is and the next place gets another. A pinned lens is a view: scroll, zoom (⌘ + scroll), point and click in it, drag it by its line, close it with Esc.';

/** At the pointer, in one surface with the hover card, which adds its rows once the pointer rests. */
export const AtThePointer: StoryObj = {
  render: () =>
    lensStory({ hint: `Move over the band. ${Pinned}`, residues: 400, place: 'pointer', values: OwnValues }),
};

/** The longest known chain: 29 residues a pixel, the letters read all the same. */
export const ALongChain: StoryObj = {
  render: () => lensStory({ hint: `Move over the band. ${Pinned}`, residues: 35_000, place: 'pointer', values: {} }),
};

/** In an element of the page: always there, as wide as it is; a pin is a popover. */
export const InThePage: StoryObj = {
  render: () =>
    lensStory({
      hint: 'Move over the band: the strip under it follows, and stays when the pointer goes into it.',
      residues: 400,
      place: 'page',
      values: OwnValues,
    }),
};

/** An application's own picture (`lens-picture`): the letters large, one value, the ruler below. */
export const AnotherPicture: StoryObj = {
  render: () =>
    lensStory({ hint: `Move over the band. ${Pinned}`, residues: 400, place: 'pointer', picture: LettersPicture }),
};

/** An overview the page draws itself: the small view is a viewer like any other, moved by the page (`view.setRange`). */
export const ThePagesOwnStrip: StoryObj = {
  render: () =>
    lensStory({ hint: 'Move over the bars, which the page draws.', residues: 400, place: 'page', ownStrip: true }),
};

/**
 * Two numbers a residue: the switch has every ruler count by the author's (`setRulerNumbering`), the lens's with it. The
 * numbers start at −12, pass over 0, skip 30 in the middle and go on from 2001: a tick stands only over its own number.
 */
export const TheAuthorsNumbers: StoryObj = {
  render: () =>
    lensStory({
      hint: `Move over the band. ${Pinned}`,
      residues: 400,
      place: 'pointer',
      values: OwnValues,
      author: true,
    }),
};
