/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import html from '@molstar/script-in-page-example/src/index.html?raw';
import practical from '@molstar/script-in-page-example/src/practical.ts?raw';
import code from '@molstar/script-in-page-example/src/start.ts?raw';
import { start } from '@molstar/script-in-page-example/start';
import { hostPage } from './host-page.js';

// A picture that is a PyMOL text (examples/script-in-page): a course's practical, the students write on.

const meta: Meta = { title: 'Embedding/A practical in PyMOL' };
export default meta;

const structure = new URL('../../../../../../data/examples/1cbs_full.bcif', import.meta.url).href;

/**
 * Check: the picture follows the text as it is written; a line that does not read is named under the text and the
 * picture stays; a line added keeps what the reader turned and colored.
 */
export const APracticalInPyMOL: StoryObj = {
  name: 'A practical in PyMOL',
  render: () =>
    hostPage({
      html,
      start: async () => [(await start(structure)).view],
      code: { 'practical.ts': practical, 'start.ts': code },
    }),
};
