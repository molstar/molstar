/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { story } from '../../_stories/support.js';
import { ModuleDemo, OrderDemo } from './contributions.js';

// Contributions (shell §2): what parts contribute, by state, and coming and going with the modules that register them.

const meta: Meta = { title: 'Shell/Contributions', parameters: { layout: 'fullscreen' } };
export default meta;

/**
 * Order by state. Layers, Inspect and Notes on the rail, Notes open. Inspect's order is a state: First, Between and
 * Last move its rail button (and its tab, docked in a group of tabs); Notes stays open, the column keeps its width,
 * folded it stays folded.
 */
export const OrderByState: StoryObj = { render: () => story(() => <OrderDemo height="100vh" />) };

/**
 * Come and go. Load the module: its Plot view and Tool item join the rail, its Ruler lies at the top with its header.
 * Open the Plot, then Unload: the rail is as before, no band, nothing greyed, and the column shows Layers again. Load
 * it again: everything is back where it was.
 */
export const ComeAndGo: StoryObj = { render: () => story(() => <ModuleDemo height="100vh" />) };
