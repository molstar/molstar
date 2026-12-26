/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import html from '@molstar/struct-parts-example/src/index.html?raw';
import code from '@molstar/struct-parts-example/src/embed.ts?raw';
import { start } from '@molstar/struct-parts-example/start';
import { hostPage } from './host-page.js';

// The viewer with a menu’s row, the inspector’s controls and the empty mark the page’s own (examples/struct-parts).

const meta: Meta = { title: 'Embedding/Parts of your own' };
export default meta;

/** Check: the club’s button opens the crystal; an atom’s menu adds to the notes; a representation has one slider. */
export const PartsOfYourOwn: StoryObj = {
  name: 'Parts of your own',
  render: () => hostPage({ html, start, code: { 'embed.ts': code } }),
};
