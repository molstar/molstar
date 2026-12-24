/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { story } from '../../../_stories/support.js';
import { state } from '../../../state.js';
import { Select, type SelectOption } from '../select.js';

const meta: Meta = { title: 'Components/Select' };
export default meta;

// Room above: a list opened over its field centers the current option on it, and moves only at the window's edge.
const panel = 'width: 320px; margin: 128px var(--msui-space-4) var(--msui-space-4);';

const drawings: SelectOption[] = [
  ['outline', 'Outline'],
  ['dots-and-lines', 'Dots & lines'],
  ['filled', 'Filled'],
  ['smooth surface', 'Smooth surface'],
];

const colorThemes: SelectOption[] = [
  'grain-id',
  'sweet-symbol',
  'strand-id',
  'element-index',
  'kind-symbol',
  'set-id',
  'set-source',
  'gradient',
  'illumination',
  'model-index',
  'object-type',
  'occupancy',
  'operator-name',
  'partial-charge',
  'body-id',
  'bead-name',
  'phase',
  'sequence-id',
  'shape-group',
  'uncertainty',
  'uniform',
].map((v) => [v, v.replace(/-/g, ' ').replace(/^./, (c) => c.toUpperCase())] as const);

const grouped: SelectOption[] = [
  ['uniform', 'Uniform'],
  ['kind-symbol', 'Kind symbol', 'Grain Property'],
  ['occupancy', 'Occupancy', 'Grain Property'],
  ['strand-id', 'Strand Id', 'Strand Property'],
  ['set-id', 'Set Id', 'Strand Property'],
  ['phase', 'Phase', 'Bead Property'],
];

/**
 * In a form (`size="sm"`): each select a control in its row; opened (the default placement), the options float over it,
 * the current option on the field's text, and the rows after it stay where they are. A long list scrolls the current
 * option to its middle.
 */
export const InAForm: StoryObj = {
  render: () =>
    story(() => {
      const repr = state('outline');
      const color = state('strand-id');
      return (
        <div class="msui-surface" style={panel}>
          <div class="msui-form">
            <span class="msui-label">Type</span>
            <Select size="sm" aria-label="Type" options={drawings} value={repr} onChange={(v) => repr.set(v)} />
            <span class="msui-label">Color</span>
            <Select
              size="sm"
              aria-label="Color theme"
              options={colorThemes}
              value={color}
              onChange={(v) => color.set(v)}
            />
            <span class="msui-label">Value</span>
            <span class="msui-value">
              {repr} · {color}
            </span>
          </div>
        </div>
      );
    }),
};

/** Grouped options: each group a fold (a chevron in its slot), the current option's open, its options a level in. */
export const Groups: StoryObj = {
  render: () =>
    story(() => {
      const value = state('set-id');
      return (
        <div class="msui-surface" style={panel}>
          <div class="msui-form">
            <span class="msui-label">Color</span>
            <Select size="sm" aria-label="Color theme" options={grouped} value={value} onChange={(v) => value.set(v)} />
          </div>
        </div>
      );
    }),
};

/**
 * Under the field (`placement="below"`), the groups an everyday pick is in open with the list (`openGroups`): the field
 * stays in sight. The second one is near the window's end: its list scrolls in the room it has, or opens over the field,
 * never on it (a low window shows both).
 */
export const Below: StoryObj = {
  render: () =>
    story(() => {
      const near = state('set-id');
      const low = state('strand-id');
      return (
        <div class="msui-surface" style={panel}>
          <div class="msui-form">
            <span class="msui-label">Color</span>
            <Select
              size="sm"
              placement="below"
              openGroups={['Grain Property']}
              aria-label="Color theme"
              options={grouped}
              value={near}
              onChange={(v) => near.set(v)}
            />
            <span class="msui-label">Value</span>
            <span class="msui-value">{near}</span>
          </div>
          <div class="msui-form" style="margin-top: max(96px, calc(100vh - 400px));">
            <span class="msui-label">Long</span>
            <Select
              size="sm"
              placement="below"
              aria-label="Long list"
              options={colorThemes}
              value={low}
              onChange={(v) => low.set(v)}
            />
          </div>
        </div>
      );
    }),
};

/**
 * Inline (`placement="inline"`): the options open under the field, in the flow, pushing the rows after
 * it down (a list meant to stay in a panel's flow).
 */
export const Inline: StoryObj = {
  render: () =>
    story(() => {
      const value = state('strand-id');
      return (
        <div class="msui-surface" style={panel}>
          <div class="msui-form">
            <span class="msui-label">Color</span>
            <Select
              size="sm"
              placement="inline"
              aria-label="Color theme"
              options={colorThemes}
              value={value}
              onChange={(v) => value.set(v)}
            />
            <span class="msui-label">Below</span>
            <span class="msui-value">This row moves down while the options are open.</span>
            <span class="msui-label">Value</span>
            <span class="msui-value">{value}</span>
          </div>
        </div>
      );
    }),
};

/**
 * Unavailable options (`disabled`): listed greyed with their reason under the label (its description and tooltip), not
 * picked by a press, skipped by the arrows; the current one unavailable, the focus opens on the first that is not.
 */
export const Unavailable: StoryObj = {
  render: () =>
    story(() => {
      const value = state('spin');
      return (
        <div class="msui-surface" style={panel}>
          <div class="msui-form">
            <span class="msui-label">Animation</span>
            <Select
              size="sm"
              aria-label="Animation"
              options={[
                ['spin', 'Spin'],
                ['rock', 'Rock'],
                ['story', 'Story'],
                ['trajectory', 'Trajectory'],
              ]}
              disabled={{
                story: 'No story: add a step in Snapshots',
                trajectory: 'No sample has more than one frame',
              }}
              value={value}
              onChange={(v) => value.set(v)}
            />
            <span class="msui-label">Value</span>
            <span class="msui-value">{value}</span>
          </div>
        </div>
      );
    }),
};

/** The two sizes, as Button's: `md` (default) a row's height, on its own; `sm` a control, in a form row. */
export const Sizes: StoryObj = {
  render: () =>
    story(() => {
      const md = state('outline');
      const sm = state('filled');
      return (
        <div class="msui-surface" style={panel}>
          <div class="msui-form">
            <span class="msui-label">md (24px)</span>
            <Select aria-label="Medium" options={drawings} value={md} onChange={(v) => md.set(v)} />
            <span class="msui-label">sm (20px)</span>
            <Select size="sm" aria-label="Small" options={drawings} value={sm} onChange={(v) => sm.set(v)} />
          </div>
        </div>
      );
    }),
};
