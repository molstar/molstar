/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import html from '@molstar/struct-canvas-example/src/index.html?raw';
import code from '@molstar/struct-canvas-example/src/embed.ts?raw';
import { start } from '@molstar/struct-canvas-example/start';
import { hostPage } from './host-page.js';

// The canvas alone (examples/struct-canvas): one call on a light and on a dark page, `background` given and not.

const meta: Meta = { title: 'Embedding/Canvas alone' };
export default meta;

/**
 * Check: a canvas with no `background` has no visible edge on its page; the scale's words are read on all four; the page's
 * font and fields are its own.
 */
export const CanvasAlone: StoryObj = {
  name: 'Canvas alone',
  render: () => hostPage({ html, start, code: { 'embed.ts': code } }),
};
