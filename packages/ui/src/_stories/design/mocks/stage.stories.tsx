/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { story } from '../../support.js';
import { CardMock } from './stage-card.js';
import { PanesMock } from './stage-panes.js';

// Mocks: crude on purpose, fake data, imported by nothing, deleted by the change that lands the built behavior.

const meta: Meta = { title: 'Design/Mocks/Stage', parameters: { layout: 'fullscreen' } };
export default meta;

/**
 * A card at the top left under the line, and the chrome that goes when nothing is touched.
 *
 * Try: step with the card's arrows; fold it and close it; turn the deck on (it takes the corner's first place); turn
 * Long text on; narrow the stage. Press Play and leave the pointer still over the stage for 3 s, then move it; try
 * again with Keep the caption on.
 *
 * What should happen: the card is under the line, under the deck where there is one, and never over either; a long text
 * scrolls within a share of the stage. While playing, the line, the deck and the corner's toolbar fade together after
 * 3 s; the caption stays or goes by the toggle; any move or key brings everything back.
 */
export const CardAndIdle: StoryObj = { render: () => story(() => <CardMock />) };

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
