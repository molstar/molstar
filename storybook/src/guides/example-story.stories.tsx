/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import packed from 'virtual:packed-app/streptavidin-story';
import { mountExample } from './example-element.js';

const meta: Meta = {
  title: 'Build with Mol*/Templates/A story in steps',
  parameters: { layout: 'fullscreen' },
};
export default meta;

/** Named as its title: one entry in the sidebar, no folder. */
export const Example: StoryObj = {
  name: 'A story in steps',
  render: () =>
    mountExample({
      title: 'A story in steps',
      lead: 'A few pictures in an order, each with its text; words in the text light up what they name. For a talk, a lesson, or the page beside a paper.',
      command: 'npx @molstar/app-cli new my-story --template story',
      change: [
        ['story.mvsj', 'the steps: their texts and their scenes'],
        ['index.html', 'the title above it, the sources below'],
        ['style.css', 'its colors and its font'],
      ],
      prompt:
        'I have my own story in kinase.mvsj. Make a page for it that I can send to my group, with a short introduction above it.',
      page: {
        title: 'The grip that does not let go',
        isFilled: (page) => !!page.querySelector('mvs-story')?.shadowRoot?.querySelector('.stories-body h1'),
      },
      name: 'streptavidin-story',
      packed,
    }),
};
