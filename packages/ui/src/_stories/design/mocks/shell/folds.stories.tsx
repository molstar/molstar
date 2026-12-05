/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { story, ThemePair } from '../../../support.js';
import { FoldsMock } from './folds.js';

const meta: Meta = { title: 'Design/Mocks/Shell/Folds', parameters: { layout: 'fullscreen' } };
export default meta;

/**
 * Folding in place (shell draft D2): the left column to its 28 px edge, the right column into the rail, a lower group
 * and the bottom group to their header.
 *
 * Try: fold the left column (its « button), the Outline group and the Notes group (their ⌄ buttons); press an edge's
 * icon, a folded header's tab or its empty part. Press "Content gone", then "Content back". Fold Outline yourself, then
 * press "Content gone" and "Content back" again. Press a Reveal button. Remove a view from its ⋯ menu; put it back
 * from the rail's ⋮ menu.
 *
 * What should happen: a folded column is a strip of its views' icons, each with its badge and its title as the tip; a
 * folded group keeps its header and tabs. "Content gone" rests Outline (folded by the part), "Content back" wakes it;
 * a fold by your hand stays folded at wake. Reveal unfolds the view's group whoever folded it. Remove from layout hides
 * the view, its place kept; Put back brings it there.
 */
export const Folds: StoryObj = {
  render: () =>
    story(() => (
      <div style="padding: 12px;">
        <ThemePair>{() => <FoldsMock />}</ThemePair>
      </div>
    )),
};
