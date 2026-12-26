/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import html from '@molstar/struct-own-words-example/src/index.html?raw';
import code from '@molstar/struct-own-words-example/src/embed.ts?raw';
import words from '@molstar/struct-own-words-example/src/words.ts?raw';
import { start } from '@molstar/struct-own-words-example/start';
import { hostPage } from './host-page.js';

// A page whose readers type selections with words of its own (examples/struct-own-words).

const meta: Meta = { title: 'Embedding/Words of your own' };
export default meta;

/** Check: each example colors a part and says how many residues; Closer look adds sticks; `pokcet` is told `pocket`. */
export const WordsOfYourOwn: StoryObj = {
  name: 'Words of your own',
  render: () => hostPage({ html, start, code: { 'words.ts': words, 'embed.ts': code } }),
};
