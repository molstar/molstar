/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { story, ThemePair } from '../../../_stories/support.js';
import { Meter, MeterList } from '../meter.js';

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

/**
 * A mark: a 1px tick through the track (hover the bar: its words are the tip, and the meter reads them after its
 * value). Over-range: a value past `max` (or under `min`) fills the bar and is drawn past its end with a notch.
 */
export const MarkAndOverRange: StoryObj = {
  render: () =>
    story(() => (
      <ThemePair>
        {() => (
          <div class="msui-surface" style="width: 240px; padding: var(--msui-space-3);">
            <MeterList>
              <Meter label="Memory" value={0.42} mark={{ at: 0.8, label: 'Limit 80%' }} />
              <Meter label="Over" value={0.95} mark={{ at: 0.8, label: 'Limit 80%' }} />
              <Meter label="Past" value={14} max={12} format={(v, _min, max) => `${v} of ${max}`} />
              <Meter label="Under" value={-2} min={0} max={12} format={(v) => `${v}`} />
            </MeterList>
          </div>
        )}
      </ThemePair>
    )),
};
