/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Note, page, story, ThemePair } from '../../../_stories/support.js';
import { CrumbBench } from './crumb-bench.js';

/**
 * The breadcrumb (breadcrumb §1) of a pick's path: the path up to the step it is at, the last the current one. Widen and
 * narrow are commands of a real `CommandManager`, their keys through its keymap (`handleKey`): ⌥↑ widen, ⌥↓ narrow.
 * Drag the width: the line is cut from the middle behind an ellipsis whose menu lists what it hides.
 */
const meta: Meta = { title: 'Components/Breadcrumb' };
export default meta;

/** The whole path where it fits: buttons a row high, a chevron between, the last the current page. */
export const Default: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <Note>Focus a side: ⌥↑ widens, ⌥↓ narrows. A step goes there; its whole label on hover.</Note>
        <ThemePair children={() => <CrumbBench width={560} />} />
      </div>
    )),
};

/** Too narrow: cut from the middle, the first and the last kept; the ellipsis's menu lists the hidden steps. */
export const Cut: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <ThemePair children={() => <CrumbBench width={260} />} />
      </div>
    )),
};
