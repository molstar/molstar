/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import html from '@molstar/view-in-page-example/src/index.html?raw';
import scene from '@molstar/view-in-page-example/src/scene.ts?raw';
import code from '@molstar/view-in-page-example/src/start.ts?raw';
import { start } from '@molstar/view-in-page-example/start';
import { hostPage } from './host-page.js';

// A described scene (examples/view-in-page): the picture beside a table, each changing the other. Its structure is read
// from the PDB, as on the example's own page.

const meta: Meta = { title: 'Embedding/A scene in a page' };
export default meta;

/**
 * Check: a row colors its residue, with no flash of the rest; one of the three residues clicked picks its
 * row; the picture has no edge on the page.
 */
export const ASceneInAPage: StoryObj = {
  name: 'A scene in a page',
  render: () => hostPage({ html, start: async () => [start().view], code: { 'scene.ts': scene, 'start.ts': code } }),
};
