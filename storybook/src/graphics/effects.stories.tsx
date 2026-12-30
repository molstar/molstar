/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { renderPage } from './page.js';
import { EffectsPage } from './pages.js';

const meta: Meta = { title: 'Graphics/Light and effects', parameters: { layout: 'fullscreen' } };
export default meta;

export const Effects: StoryObj = { name: 'Light and effects', render: () => renderPage(EffectsPage) };
