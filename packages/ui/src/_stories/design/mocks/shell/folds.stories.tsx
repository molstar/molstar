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
 * to its header, the bottom group to one button (where: the `bottomFold` switch, `rail` or `handle`).
 *
 * Try: fold the left column (its « button), the Outline group and the Notes group (their ⌄ buttons); press an edge's
 * icon, a folded header's tab or its empty part. Press "Content gone", then "Content back". Fold Outline yourself, then
 * press "Content gone" and "Content back" again. Press a Reveal button. Remove a view from its ⋯ menu; put it back
 * from the rail's ⋮ menu. Read a header from its start: the title, the view's own actions (Files: New file), ⋯, then
 * the fold button last; open ⋯ (Fold, Move…, Float, Remove from layout, Reset layout).
 *
 * What should happen: a folded column is a strip of its views' icons, each with its badge and its title as the tip; a
 * folded lower group keeps its header and tabs. The folded bottom group leaves no band: one button with Notes' badge
 * (1) and its title as the tip, in the rail's foot or as a tab at the main area's bottom edge; a press unfolds it on the
 * view shown last. "Content gone" rests Outline (folded by the part), "Content back" wakes it;
 * a fold by your hand stays folded at wake. Reveal unfolds the view's group whoever folded it. Remove from layout hides
 * the view, its place kept; Put back brings it there. Reset layout puts every group back as it started.
 */
export const Folds: StoryObj = {
  render: () =>
    story(() => (
      <div style="padding: 12px;">
        <ThemePair>{() => <FoldsMock />}</ThemePair>
      </div>
    )),
};
