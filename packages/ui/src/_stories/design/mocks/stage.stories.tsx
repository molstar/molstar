/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { story } from '../../support.js';
import { PanesMock } from './stage-panes.js';

// Mocks: crude on purpose, fake data, imported by nothing, deleted by the change that lands the built behavior.

const meta: Meta = { title: 'Design/Mocks/Stage', parameters: { layout: 'fullscreen' } };
export default meta;

/**
 * Several stages in the main area, a label each, one toolbar between them.
 *
 * Try: pick 1, 2 and 4 panes; click a pane; drag the line between them; double-click a label, and again; change what a
 * pane shows by its label's menu; turn Linked off and drag in a pane.
 *
 * What should happen: each pane says what it shows at its top left; the active one has an edge and the toolbar, which
 * moves with it. A double click fills the area with one pane and back. Linked panes move together.
 */
export const Panes: StoryObj = { render: () => story(() => <PanesMock />) };
