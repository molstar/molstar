/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import html from '@molstar/parts-in-page-example/src/index.html?raw';
import lesson from '@molstar/parts-in-page-example/src/lesson.ts?raw';
import code from '@molstar/parts-in-page-example/src/start.ts?raw';
import { start } from '@molstar/parts-in-page-example/start';
import { hostPage } from './host-page.js';

// A picture said in parts (examples/parts-in-page): a lesson's text beside it, a step each. Its structure is read from the
// PDB, as on the example's own page.

const meta: Meta = { title: 'Embedding/A lesson in parts' };
export default meta;

/**
 * Check: each step's button changes the picture with no flash of the protein; the zinc's four distances and
 * the angle are read at a glance; the picture has no edge on the page.
 */
export const ALessonInParts: StoryObj = {
  name: 'A lesson in parts',
  render: () => hostPage({ html, start: async () => [start().view], code: { 'lesson.ts': lesson, 'start.ts': code } }),
};
