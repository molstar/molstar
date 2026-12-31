/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { renderPage } from './page.js';
import { MarkingPage } from './pages.js';

const meta: Meta = { title: 'Graphics/Marking and picking', parameters: { layout: 'fullscreen' } };
export default meta;

export const Marking: StoryObj = { name: 'Marking and picking', render: () => renderPage(MarkingPage) };
