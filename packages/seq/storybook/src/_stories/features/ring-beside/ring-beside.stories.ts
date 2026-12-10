/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { exampleStory } from '../../examples/example-root.js';
import { BesideBandConfig, openRegion, RingBesideView } from './view.js';

// Ring beside its region (Design/Layouts, A ring beside the linear section it leads): a short band holding a whole
// genome's ring and the region its window shows. The viewer and its SVG export side by side.

const meta: Meta = { title: 'Features/Ring beside its region' };
export default meta;

/**
 * A band of 72 px: the fake genome's 24 blocks as a 72 px ring at the band's start, its window an arc in the accent
 * over the third block; the region's ruler, genes and density after it. Press anywhere on the ring's band to centre
 * the region there, drag the arc to pan it round the genome, drag an end of the arc to widen or narrow it; a zoom or a
 * pan of the region moves the arc. The export draws the ring and the region as the viewer shows them.
 */
export const ShortBand: StoryObj = {
  render: () => exampleStory(RingBesideView, { config: BesideBandConfig, opening: openRegion }),
};
