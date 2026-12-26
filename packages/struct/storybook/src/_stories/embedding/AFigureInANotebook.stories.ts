/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import html from '@molstar/struct-notebook-example/src/index.html?raw';
import code from '@molstar/struct-notebook-example/src/embed.ts?raw';
import page from '@molstar/struct-notebook-example/src/start.ts?raw';
import css from '@molstar/struct-notebook-example/src/look.css?raw';
import { start } from '@molstar/struct-notebook-example/start';
import { hostPage } from './host-page.js';

// An entry of a lab notebook (examples/struct-notebook): the viewer's Scene in two places of a page.

const meta: Meta = { title: 'Embedding/A figure in a notebook' };
export default meta;

const story = (theme: 'light' | 'dark') =>
  hostPage({
    html,
    css,
    start: (file) => start(file, theme),
    code: { 'embed.ts': code, 'look.css': css, 'start.ts': page },
  });

/**
 * Check: a row picked in the margin opens beneath the figure; Styles opens under its button; water hidden, a note, Save entry, then the story opened again: as saved.
 */
export const Light: StoryObj = { render: () => story('light') };

export const Dark: StoryObj = { render: () => story('dark') };
