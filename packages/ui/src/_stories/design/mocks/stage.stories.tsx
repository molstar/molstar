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
import { StripMock } from './stage-strip.js';
import { ToolsMock } from './stage-tools.js';

// Mocks: crude on purpose, fake data, imported by nothing, deleted by the change that lands the built behavior.

const meta: Meta = { title: 'Design/Mocks/Stage', parameters: { layout: 'fullscreen' } };
export default meta;

/**
 * The toolbar line with a menu inside the tool group, a path where nothing is selected, and tools that claim the drag.
 *
 * Try: with Select on, drag the canvas (it pans) and click shapes (Shift adds); hover Select's corner mark and change
 * its level; turn Level in words on and off. Press a step of the path at the line's start, then select something and clear it. Pick Draw: drag makes a
 * shape; change its mode on the chip; hold Space and drag (it pans); press Escape in mid drag, then again. Pick Erase
 * and drag over shapes.
 *
 * What should happen: the level is the Select tool's own menu, inside the group. The line's subject is the path while
 * nothing is selected and the selection's count while something is, in one place. While a tool is on a drag is the
 * tool's, Space gives it back to the canvas, and Escape cancels the drag first, then ends the tool.
 */
export const LineAndTools: StoryObj = { render: () => story(() => <ToolsMock />) };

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

/**
 * A strip reordered along its axis.
 *
 * Try: drag a card sideways past others, beyond the strip's end (it scrolls), and release; press Escape in mid drag;
 * focus a card and press Alt+← and Alt+→; click a card without moving it.
 *
 * What should happen: a line shows between the cards where it lands; the card dragged is dimmed; a cancelled drag moves
 * nothing; the keys move it by one and keep its focus; a click picks it.
 */
export const Strip: StoryObj = { render: () => story(() => <StripMock />) };
