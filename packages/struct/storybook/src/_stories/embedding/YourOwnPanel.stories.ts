/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import html from '@molstar/struct-react-panel-example/src/index.html?raw';
import react from '@molstar/struct-react-panel-example/src/panel.tsx?raw';
import plain from '@molstar/struct-react-panel-example/src/plain.ts?raw';
import { startPlain, startReact } from '@molstar/struct-react-panel-example/start';
import { hostPage } from './host-page.js';

// A panel of the page’s own beside the canvas (examples/struct-react-panel): the plugin’s commands, its scene followed.

const meta: Meta = { title: 'Embedding/Your own panel' };
export default meta;

/** Check: a box hides and shows its component; the boxes follow the scene; Reset turns the camera back. */
export const PlainDom: StoryObj = {
  name: 'Plain DOM',
  render: () => hostPage({ html, section: 'plain', start: startPlain, code: { 'plain.ts': plain } }),
};

/** The same in React, in its strict mode (each effect run twice: one canvas is left). */
export const React: StoryObj = {
  render: () => hostPage({ html, section: 'react', start: startReact, code: { 'panel.tsx': react } }),
};
