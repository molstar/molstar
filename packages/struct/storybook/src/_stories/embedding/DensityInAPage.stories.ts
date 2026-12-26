/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import html from '@molstar/struct-density-example/src/index.html?raw';
import code from '@molstar/struct-density-example/src/embed.ts?raw';
import page from '@molstar/struct-density-example/src/start.ts?raw';
import css from '@molstar/struct-density-example/src/look.css?raw';
import { start } from '@molstar/struct-density-example/start';
import { hostPage } from './host-page.js';

// A ligand in its density (examples/struct-density): one slider and a color of the viewer's, a color input of the page's.

const meta: Meta = { title: 'Embedding/One slider for a density' };
export default meta;

const story = (theme: 'light' | 'dark') =>
  hostPage({
    html,
    css,
    file: '1cbs_full.bcif',
    start: (file) => start(file, theme),
    code: { 'embed.ts': code, 'look.css': css, 'start.ts': page },
  });

/**
 * Check: the density comes from PDBe's server (with no network the slider says that it waits, the page why); the slider
 * moves the mesh, one undo step a drag; a verdict in the list brings its level back; the ligand's color is the page's input.
 */
export const Light: StoryObj = { render: () => story('light') };

export const Dark: StoryObj = { render: () => story('dark') };
