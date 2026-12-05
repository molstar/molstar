/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { story, ThemePair } from '../../../support.js';
import { PlacementsMock } from './placements.js';

const meta: Meta = { title: 'Design/Mocks/Shell/Placements', parameters: { layout: 'fullscreen' } };
export default meta;

/**
 * Views placed on the stage (shell draft D4): a stand-in Chart and Properties, placed replace, beside on each side,
 * over, off.
 *
 * Try: press Chart (it comes beside, at the right); open its ⌄ menu and place it at each side, then Replace the content,
 * then Over the content; place Properties over; press Escape; open Properties' menu (its Beside rows); press a view's ✕.
 *
 * What should happen: beside takes 40 % of the free rectangle at its side and the content keeps the rest ("content"
 * readout); replace shows the view alone, the content paused under it; over lays the view 8 px inside the content's
 * rectangle, the content dimmed to 60 %. A second over ends the first; Escape removes the over view. Properties' Beside
 * rows are greyed with the reason "Properties is too wide to sit beside the content". The motion ("motion" readout): to
 * or from off a cut, into or out of over a fade, between beside and replace (or sides) a slide; reduced motion a fade.
 */
export const Placements: StoryObj = {
  render: () =>
    story(() => (
      <div style="padding: 12px;">
        <ThemePair>{() => <PlacementsMock />}</ThemePair>
      </div>
    )),
};
