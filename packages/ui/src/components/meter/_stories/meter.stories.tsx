/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { story, ThemePair } from '../../../_stories/support.js';
import { Meter } from '../meter.js';

const meta: Meta = { title: 'Components/Meter' };
export default meta;

/**
 * A small meter: its label muted, a 4px bar (the sunken track, the accent fill) and its value in words, one line a row
 * high; `role="meter"`, named by its label. Empty, part way, full, and with its own words.
 */
export const Meter_: StoryObj = {
  name: 'Meter',
  render: () =>
    story(() => (
      <ThemePair>
        {() => (
          <div class="msui-surface" style="display: grid; width: 240px; padding: var(--msui-space-3);">
            <Meter label="Empty" value={0} />
            <Meter label="Memory" value={0.42} />
            <Meter label="Full" value={1} />
            <Meter label="Loaded" value={7} max={12} format={(v, _min, max) => `${v} of ${max}`} />
          </div>
        )}
      </ThemePair>
    )),
};
