/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { exampleStory } from '../../examples/example-root.js';
import { FoldedBandConfig, FoldedSectionsView } from './view.js';

// Folded sections (Design/Track groups, A section folded to one line): a short band of three sections, each folded to
// one line or open, the fold the reader's (session state). The viewer and its SVG export side by side.

const meta: Meta = { title: 'Features/Folded sections' };
export default meta;

/**
 * A band of 92 px: Alpha and Gamma folded to their line (the chevron, the name, the range in view and the item lit,
 * over their domains in one lane), Beta open under its header line (▾ and its name), its tracks scrolled inside the
 * line's height. Press a ▸ or Enter on a line to open it, the ▾ or Fold in a section's menu to fold it (not undone: a
 * fold is the reader's); hover a domain of Beta to see it lit on no other line (each protein its own system). The
 * export draws the lines and the header line without their chevrons.
 */
export const ShortBand: StoryObj = { render: () => exampleStory(FoldedSectionsView, { config: FoldedBandConfig }) };
