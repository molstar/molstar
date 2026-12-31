/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import packed from 'virtual:packed-app/lysozyme-places';
import { mountExample } from './example-element.js';

const meta: Meta = {
  title: 'Build with Mol*/Templates/Places in a protein',
  parameters: { layout: 'fullscreen' },
};
export default meta;

/** Named as its title: one entry in the sidebar, no folder. */
export const Example: StoryObj = {
  name: 'Places in a protein',
  render: () =>
    mountExample({
      title: 'Places in a protein',
      lead: 'A list of places beside the picture: each goes there and says what it is. For a protein that you want to explain one part at a time.',
      command: 'npx @molstar/app-cli new my-protein',
      change: [
        ['places.js', 'the structure, the places, the words, the sources'],
        ['style.css', 'its colors and its font'],
        ['app.js', 'how it works; leave it for later'],
      ],
      prompt:
        'Make this page about hemoglobin: the heme, the histidine that holds it, and where the four chains meet. Say where each fact is from.',
      page: { title: 'How lysozyme opens bacteria', isFilled: (page) => !!page.querySelector('#places button') },
      name: 'lysozyme-places',
      packed,
    }),
};
