/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive } from '@molstar/core/reactive';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Heading, Note, story, ThemePair } from '../../../_stories/support.js';
import { type Child, onCleanup } from '../../../dom/index.js';
import { state } from '../../../state.js';
import { installTooltips } from '../../tooltip/tooltip.js';
import { type SwatchOption, Swatches } from '../swatches.js';

const meta: Meta = { title: 'Components/Swatches' };
export default meta;

function Panel(props: { width?: number; children: Child }) {
  return (
    <div
      ref={(el: HTMLElement) => onCleanup(installTooltips(el))}
      class="msui-surface"
      style={`display: grid; gap: var(--msui-space-3); width: ${props.width ?? 300}px; padding: var(--msui-space-3); border-radius: var(--msui-radius-lg);`}
    >
      {props.children}
    </div>
  );
}

/** The common color themes (data colors: they keep their values in every theme). */
const themes: SwatchOption<string>[] = [
  { value: 'chain-id', label: 'Chain ID', colors: ['#1b9e77', '#d95f02', '#7570b3', '#e7298a'] },
  { value: 'element-symbol', label: 'Element symbol', colors: ['#909090', '#3050f8', '#ff0d0d', '#ffff30'] },
  { value: 'secondary-structure', label: 'Secondary structure', colors: ['#ff0080', '#ffc800', '#ffffff'] },
  { value: 'hydrophobicity', label: 'Hydrophobicity', colors: ['#2166ac', '#f7f7f7', '#b2182b'] },
  { value: 'uniform', label: 'Uniform', colors: ['#9aa3ad'], dot: true },
];

const names: Record<string, string> = {
  ...Object.fromEntries(themes.map((t) => [t.value, t.label])),
  'b-factor': 'B-factor',
};

/**
 * The common color themes under a caption naming the picked one; the picked tile ringed (`--msui-picked-ring`); a
 * single color to set (Uniform) dotted. Tab reaches the picked tile; the arrows, Home and End move and pick. Light and
 * dark: the tiles keep their colors.
 */
export const Themes: StoryObj = {
  render: () =>
    story(() => (
      <ThemePair>
        {() => {
          const theme = state('chain-id');
          return (
            <Panel>
              <Swatches label="Color" options={themes} value={theme} />
            </Panel>
          );
        }}
      </ThemePair>
    )),
};

/**
 * A value with no shortcut (set from the theme's select): the caption still names it (`valueLabel`), no tile is
 * ringed. Narrow: the strip wraps by whole tiles, two units apart both ways; a disabled tile says why.
 */
export const OutsideAndNarrow: StoryObj = {
  render: () =>
    story(() => {
      const theme = state('b-factor');
      return (
        <div style="display: grid; gap: var(--msui-space-3); padding: var(--msui-space-4);">
          <Heading>A value without a shortcut</Heading>
          <Panel>
            <Swatches label="Color" options={themes} value={theme} valueLabel={derive(theme, (t) => names[t] ?? t)} />
          </Panel>
          <Heading>Narrow, one disabled</Heading>
          <Panel width={150}>
            <Swatches
              label="Color"
              options={themes.map((t) => (t.value === 'hydrophobicity' ? { ...t, disabled: 'No residues' } : t))}
              value="uniform"
            />
          </Panel>
          <Note>Hover a tile for its name.</Note>
        </div>
      );
    }),
};

/**
 * A single color set in place (`color`): the Uniform tile is painted with the color in effect; a press on it (or Enter,
 * Space) picks it and opens `ColorPicker` in a `Popover` from the tile, over the panel's column; picked already, a
 * press opens it again. Escape closes it, the focus back on the tile; nothing above the strip moves (styles §6).
 */
export const UniformColor: StoryObj = {
  render: () =>
    story(() => {
      const theme = state('uniform');
      const color = state(0x3362b2);
      return (
        <div style="display: grid; gap: var(--msui-space-3); padding: var(--msui-space-4);">
          <Panel>
            <Swatches
              label="Color"
              options={themes}
              value={theme}
              color={{ value: color, onChange: (c) => color.set(c) }}
            />
          </Panel>
          <Note>color: {derive(color, (c) => `#${c.toString(16).padStart(6, '0')}`)}</Note>
        </div>
      );
    }),
};
