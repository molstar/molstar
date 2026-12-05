/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { story, ThemePair } from '../../../support.js';
import { HomesMock } from './homes.js';

const meta: Meta = { title: 'Design/Mocks/Shell/Homes', parameters: { layout: 'fullscreen' } };
export default meta;

/**
 * Homes at the left, the right and the bottom, and views registered after mount (shell draft D5, D7).
 *
 * Try: fold the bottom group, then press "Register Search at the left" and "Register Output at the bottom". Unfold the
 * bottom group (its one button: in the rail's foot, or the handle with the `bottomFold` switch at `handle`).
 *
 * What should happen: Search joins the left group as a tab after Files; Files stays the active view. Output joins the
 * folded bottom group folded: its button's badge becomes 4 and its tip "Notes · Output", the group stays folded and
 * Notes stays active. Nothing else moves; a home that was not there would be made at its side, never at the right.
 */
export const Homes: StoryObj = {
  render: () =>
    story(() => (
      <div style="padding: 12px;">
        <ThemePair>{() => <HomesMock />}</ThemePair>
      </div>
    )),
};
