/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import html from '@molstar/struct-panel-example/src/index.html?raw';
import code from '@molstar/struct-panel-example/src/embed.ts?raw';
import css from '@molstar/struct-panel-example/src/look.css?raw';
import { start } from '@molstar/struct-panel-example/start';
import { hostPage } from './host-page.js';

// One panel of the viewer in a page’s own sidebar (examples/struct-panel): Export beside the canvas alone.

const meta: Meta = { title: 'Embedding/A panel in a page' };
export default meta;

const page = (theme: 'light' | 'dark') =>
  hostPage({ html, css, start: (file) => start(file, theme), code: { 'embed.ts': code, 'look.css': css } });

/**
 * Check: the panel is part of the sidebar (its font, colors, no edge of its own); Export image and Copy the caption answer
 * at its foot; Write down this view opens Camera; the page's button turns all of it.
 */
export const Light: StoryObj = { render: () => page('light') };

export const Dark: StoryObj = { render: () => page('dark') };
