/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import html from '@molstar/struct-mutants-example/src/index.html?raw';
import code from '@molstar/struct-mutants-example/src/embed.ts?raw';
import page from '@molstar/struct-mutants-example/src/start.ts?raw';
import css from '@molstar/struct-mutants-example/src/look.css?raw';
import { start } from '@molstar/struct-mutants-example/start';
import { hostPage } from './host-page.js';

// Choosing residues in a page of its own (examples/struct-mutants): the viewer's Selection panel, field and bar.

const meta: Meta = { title: 'Embedding/Picking residues in a page' };
export default meta;

const story = (theme: 'light' | 'dark') =>
  hostPage({
    html,
    css,
    file: '1tup.bcif',
    start: (file) => start(file, theme),
    code: { 'embed.ts': code, 'look.css': css, 'start.ts': page },
  });

/**
 * Check: a click on the structure adds a variant to the table, ✕ takes it off the structure too; `B:241` and Add in the
 * field; `resn (ARG` is refused under the field; the bar under the picture opens Color in the panel beside it.
 */
export const Light: StoryObj = { render: () => story('light') };

export const Dark: StoryObj = { render: () => story('dark') };
