/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { story, ThemePair } from '../../../support.js';
import { DockingMock } from './docking.js';

const meta: Meta = { title: 'Design/Mocks/Shell/Docking', parameters: { layout: 'fullscreen' } };
export default meta;

/**
 * The main area beside or under the parts (shell draft D1). One layout, a switch `beside` | `over`.
 *
 * Try: switch to `over`, then fold and unfold the left, the right and the bottom parts (the buttons, or the parts' own
 * fold buttons and edges). Press the canvas, then press a key.
 *
 * What should happen: in `beside` the canvas ends where the parts begin (its size changes as they fold); in `over` the
 * canvas fills the box and never changes size ("canvas" readout steady), the parts are opaque over its margins. The
 * dashed outline is the free rectangle; the marker slides to its centre (200 ms, none under reduced motion). The right
 * column folds into the rail: only the rail stays, its buttons the column's views (never a second strip). The bottom
 * group folds to one button, the main area at full height: in the rail's foot under a hairline (`bottomFold: rail`), or
 * a small tab at the main area's bottom edge (`handle`); a press on it unfolds the group. A press on
 * the canvas focuses it in `over` (and in `beside` with focusOnPress): a ring and the line "keys reach the canvas".
 */
export const Docking: StoryObj = {
  render: () =>
    story(() => (
      <div style="padding: 12px;">
        <ThemePair>{() => <DockingMock />}</ThemePair>
      </div>
    )),
};
