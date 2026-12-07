/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { story } from '../../_stories/support.js';
import { PlacementsDemo } from './placements.js';

// Views placed on the stage (shell §2.1, Placements): one operation `place`, its rows in each view's toolbar item and
// in Move to, a refusal in the app's words, Escape removing the view over the content, the motion by what changes.

const meta: Meta = { title: 'Shell/Placements', parameters: { layout: 'fullscreen' } };
export default meta;

/**
 * A stand-in Chart and Properties on a shell in `over` (Files at the left). Each toolbar item: a press toggles the view
 * (off to its last placement, else off); its menu (↓ on the button, or hover) offers the placements as a choice.
 *
 * Try: press Chart (it comes beside, at the right); from its menu place it Beside the content at the left, the bottom,
 * the top; then Replace the content; then Over the content; place Properties Over the content; press Escape; open
 * Properties' menu (its Beside rows); right-click a pane's header (Move to holds the same placements).
 *
 * What should happen: beside takes 40 % of the free rectangle at its side, the content keeping the rest (the dashed
 * outline and its centre, the "content" readout); replace shows the view alone, the content away under it; over lays
 * the view 8 px inside the content's share, the content dimmed to 60 %. A second over ends the first; Escape removes
 * the over view and the focus returns to the scene. Properties' Beside rows are greyed with the reason "Properties is
 * too wide to sit beside the content". The motion ("motion" readout): to or from off a cut, into or out of over a fade,
 * between beside and replace (or sides) a slide; with reduced motion a fade at most.
 */
export const Placements: StoryObj = {
  render: () => story(() => <PlacementsDemo height="100vh" />),
};

/** Chart placed over the content as the story opens: Escape removes it, the scene takes the focus. */
export const Over: StoryObj = {
  render: () => story(() => <PlacementsDemo height="100vh" setup={(s) => s.place('chart', 'over')} />),
};
