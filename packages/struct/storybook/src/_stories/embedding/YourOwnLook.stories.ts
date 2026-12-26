/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import html from '@molstar/struct-own-look-example/src/index.html?raw';
import code from '@molstar/struct-own-look-example/src/embed.ts?raw';
import css from '@molstar/struct-own-look-example/src/look.css?raw';
import { start } from '@molstar/struct-own-look-example/start';
import { hostPage } from './host-page.js';

// The viewer in the page’s colors and font (examples/struct-own-look): theme tokens, light and dark.

const meta: Meta = { title: 'Embedding/Your own look' };
export default meta;

const page = (theme: 'light' | 'dark') =>
  hostPage({ html, css, start: (file) => start(file, theme), code: { 'look.css': css, 'embed.ts': code } });

/** Check: panels, menus and tips in the page's colors and font; the page's button turns both, the canvas too. */
export const Light: StoryObj = { render: () => page('light') };

export const Dark: StoryObj = { render: () => page('dark') };
