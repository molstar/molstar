/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { story, ThemePair } from '../../../_stories/support.js';
import { HeadDemo } from './item-line.js';

const meta: Meta = { title: 'Components/ItemLine' };
export default meta;

/**
 * A line of items in a view's head: an action with a menu, a field, a toggle and an action that never leaves the line.
 *
 * Try: narrow the head with the slider to its least and widen it again; open the ⋯ at the line's end; Tab into the line
 * and move along it.
 *
 * What should happen: the field goes first, then the toggle, then Sort (its words first): each a row of the one ⋯. Add
 * keeps its icon to the end. Nothing is cut and nothing wraps; the stage's line is the same part with surfaces
 * (Stage/ToolbarLine).
 */
export const InAHead: StoryObj = {
  render: () => story(() => <ThemePair>{() => <HeadDemo />}</ThemePair>),
};
