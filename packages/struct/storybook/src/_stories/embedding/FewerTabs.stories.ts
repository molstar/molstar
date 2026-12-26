/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import html from '@molstar/struct-less-tabs-example/src/index.html?raw';
import code from '@molstar/struct-less-tabs-example/src/embed.ts?raw';
import { start } from '@molstar/struct-less-tabs-example/start';
import { hostPage } from './host-page.js';

// The viewer less three tabs, with one of the page’s own (examples/struct-less-tabs).

const meta: Meta = { title: 'Embedding/Fewer tabs' };
export default meta;

/** Check: opens on Notes, no Home, State tree, Snapshots or Animation; a click on a residue shows its note. */
export const FewerTabs: StoryObj = {
  name: 'Fewer tabs',
  render: () => hostPage({ html, start, code: { 'embed.ts': code } }),
};
