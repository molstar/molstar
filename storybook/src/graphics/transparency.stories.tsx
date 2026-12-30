/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { renderPage } from './page.js';
import { TransparencyPage } from './pages.js';

const meta: Meta = { title: 'Graphics/Transparency', parameters: { layout: 'fullscreen' } };
export default meta;

export const Transparency: StoryObj = { name: 'Transparency', render: () => renderPage(TransparencyPage) };
