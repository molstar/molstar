/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import html from '@molstar/struct-in-page-example/src/index.html?raw';
import code from '@molstar/struct-in-page-example/src/embed.ts?raw';
import { start } from '@molstar/struct-in-page-example/start';
import { hostPage } from './host-page.js';

// The whole viewer in a page (examples/struct-in-page), and one in an element with no height.

const meta: Meta = { title: 'Embedding/The viewer in a page' };
export default meta;

/**
 * Check: the focus stays in the page's field while the viewer starts, and what is typed there runs nothing in it; the
 * console names the element with no height.
 */
export const TheViewerInAPage: StoryObj = {
  name: 'The viewer in a page',
  render: () => hostPage({ html, start, code: { 'embed.ts': code } }),
};
