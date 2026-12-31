/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { renderPage } from './page.js';
import { ClippingPage } from './pages.js';

const meta: Meta = { title: 'Graphics/Clipping', parameters: { layout: 'fullscreen' } };
export default meta;

export const Clipping: StoryObj = { name: 'Clipping', render: () => renderPage(ClippingPage) };
