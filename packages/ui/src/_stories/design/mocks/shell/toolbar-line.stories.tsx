/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { story, ThemePair } from '../../../support.js';
import { ToolbarLineMock } from './toolbar-line.js';

const meta: Meta = { title: 'Design/Mocks/Shell/ToolbarLine', parameters: { layout: 'fullscreen' } };
export default meta;

/**
 * The toolbar line (shell draft D3): one line over the main area, 8 px in from the free rectangle's top, left and right.
 *
 * Try: drag the width slider down from its widest, then up again; fold and unfold the left column; turn the chip off
 * and on. Press the ⋯, the View menu and, when narrow, the one menu.
 *
 * What should happen: at full width every segment shows (`full`); the options' fields go under their ⋯ first, by their
 * declared widths; below 800 px of free width the view segment is one "View" menu (`view-menu`); compact (the stage
 * under 480 px) the whole line is one menu whose face is the active tool's icon (`one-menu`: the tools as a choice,
 * the options, the view rows). The chip ("Editing · Done") is never cut. Folding the left column moves the line with
 * the free rectangle. Text is greyed with its reason. Never a second line.
 */
export const ToolbarLine: StoryObj = {
  render: () =>
    story(() => (
      <div style="padding: 12px;">
        <ThemePair>{() => <ToolbarLineMock />}</ThemePair>
      </div>
    )),
};
