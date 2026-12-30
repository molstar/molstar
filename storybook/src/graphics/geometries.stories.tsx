/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { renderPage } from './page.js';
import { GeometriesPage } from './pages.js';

const meta: Meta = { title: 'Graphics/Geometries', parameters: { layout: 'fullscreen' } };
export default meta;

export const Geometries: StoryObj = { name: 'Geometries', render: () => renderPage(GeometriesPage) };
