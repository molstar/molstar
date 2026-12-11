/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { hostLinkStory } from './host-link-root.js';

// The host link (Design/Structure syncing, a host's own objects): a Seq* view beside a host's list of items, linked by
// `linkHost` through two maps the host gives (a Location to its items and back). Items 1 and 2 overlap, so a position
// there is two items; item 3 is two ranges, so one item lights two places. What crosses is listed under it.

const meta: Meta = { title: 'Features/Host link' };
export default meta;

/**
 * Hover a position in Seq*: the items it falls in light in the list (positions 6–8: items 1 and 2). Hover an item in
 * the list: its ranges light in Seq* (item 3: two ranges). Click either side to select; Cmd/Ctrl+click toggles an item
 * in the list. What comes in is never sent back.
 */
export const HoverAndSelect: StoryObj = {
  render: () =>
    hostLinkStory({
      hint: 'Hover a position of the sequence: its items light in the list (where items 1 and 2 overlap, both). Hover an item: its ranges light in Seq* (item 3 is two ranges). Click or drag on the sequence to select; click an item to select it (Cmd/Ctrl+click toggles). The log lists what crossed: what came in is never sent back.',
    }),
};
