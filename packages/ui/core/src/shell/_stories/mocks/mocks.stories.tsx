/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { story } from '../../../_stories/support.js';
import { BesideFitMock } from './beside-fit.js';

// The shell's mocks waiting on their design's gate: crude on purpose, nothing in them is the shell. Each is deleted by
// the change that builds it.

const meta: Meta = { title: 'Design/Mocks', parameters: { layout: 'fullscreen' } };
export default meta;

/**
 * A pane beside the content as long as its content: the plot's pane at the top of its side, the content below it (press
 * it). Drag the frame's free end to keep a length, double-click it to fit again; the splitter along runs the frame's
 * edge. Change the plot's size and the side.
 */
export const BesideFit: StoryObj = { render: () => story(() => <BesideFitMock />) };
