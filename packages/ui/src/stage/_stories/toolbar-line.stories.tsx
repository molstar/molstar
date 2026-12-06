/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { story, ThemePair } from '../../_stories/support.js';
import { ToolbarLineDemo } from './toolbar-line.js';

const meta: Meta = { title: 'Stage/ToolbarLine', parameters: { layout: 'fullscreen' } };
export default meta;

/**
 * The toolbar line (stage §3.2): one line over the content, 8 px in from its top, left and right.
 *
 * Try: pick each tool; hover Text; turn the chip off and on; press Done on the chip.
 *
 * What should happen: the segments read chip, tools, options, view, left to right, each 36 px high, on one line. The
 * active tool is pressed; Text is greyed and its tooltip gives the reason. The chip shows for any tool but Select and
 * is never cut; Done picks Select (the chip goes). Grid and Snap toggle.
 */
export const ToolbarLine: StoryObj = {
  render: () => story(() => <ThemePair>{() => <ToolbarLineDemo />}</ThemePair>),
};
