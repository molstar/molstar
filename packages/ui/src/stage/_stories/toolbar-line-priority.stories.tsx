/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { story, ThemePair } from '../../_stories/support.js';
import { ToolbarLinePriorityDemo } from './toolbar-line-priority.js';

const meta: Meta = { title: 'Stage/Toolbar line', parameters: { layout: 'fullscreen' } };
export default meta;

/**
 * Items yield by priority (stage §3.2): two tool groups (Pick, Draw), the measure's activity (Undo point, Done), a
 * subject of 1 to 40,000 items with three actions (Remove greyed with its reason), two option fields and five view
 * buttons (Zoom to fit at priority 35).
 *
 * Try: drag the width from 1600 down to 360 and back; toggle the activity; step the selection from none to 40,000;
 * open the menus as they appear; below 480 px, open the View menu.
 *
 * What should happen: one line at every width. Narrowing, the fields go under their ⋯ first (the second first), then
 * the view's buttons to its View menu (Zoom to fit last, it keeps its "Fit" longest), then the subject falls to its
 * least width (its words cut in their middle, their count and their end kept), then to one button with its count as a
 * badge (its menu Hide, Copy, Remove greyed, Clear) and its ⋯; then the tools fold into one menu whose sections are
 * Pick and Draw; the activity narrows to its icons last. Toggling the activity, the tools and the view stay where they
 * are: the subject gives the room. Below 480 px (compact): Measure, the activity's icons, the subject's badge and ⋯,
 * and the View menu holding the other tools, the fields and the view.
 */
export const ByPriority: StoryObj = {
  name: 'By priority',
  render: () => story(() => <ThemePair>{() => <ToolbarLinePriorityDemo />}</ThemePair>),
};
