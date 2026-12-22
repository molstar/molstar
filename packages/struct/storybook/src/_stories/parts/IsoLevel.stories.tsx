/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { derive } from '@molstar/core/reactive';
import { onCleanup } from '@molstar/ui/dom';
import { state } from '@molstar/ui/state';
import { type LevelUnit, levelText } from '@molstar/struct-viewer/parts/iso-level/units';
import { installTooltips } from '@molstar/ui/components/tooltip/tooltip';
import { type IsoLevel, IsoLevelControl } from '@molstar/struct-viewer/parts/iso-level/iso-level';
import { density } from '../patterns/data.js';
import { story } from './support.js';

const meta: Meta = { title: 'Viewer/Parts/Iso level' };
export default meta;

const panel = 'width: 320px; margin: var(--msui-space-4);';

/** A difference map: symmetric around zero, with thin tails both ways (the + and − peaks). */
function difference(): ReturnType<typeof density> {
  const bins = 96;
  const counts = Float64Array.from({ length: bins }, (_, i) => {
    const x = ((i + 0.5) / bins) * 2 - 1;
    return Math.round(4000 * Math.exp(-((x / 0.1) ** 2) / 2) + 40 * Math.exp(-((x / 0.4) ** 2) / 2));
  });
  return { stats: { min: -1, max: 1, mean: 0, sigma: 0.12 }, histogram: { min: -1, max: 1, counts } };
}

/** A density map: one level at 1.5 σ on the long right tail. Drag on the plot or use the arrow keys. */
export const Density: StoryObj = {
  render: () =>
    story(() => {
      const { stats, histogram } = density();
      const levels = state<readonly IsoLevel[]>([
        { id: 'surface', label: 'Surface', value: stats.mean + 1.5 * stats.sigma, color: 0x3362b2 },
      ]);
      const unit = state<LevelUnit>('sigma');
      const commits = state(0);
      let before = levels.value;
      return (
        <div ref={(el: HTMLElement) => onCleanup(installTooltips(el))} class="msui-surface" style={panel}>
          <IsoLevelControl
            stats={stats}
            histogram={histogram}
            levels={levels}
            unit={unit}
            onChange={(id, value) => levels.set(levels.value.map((l) => (l.id === id ? { ...l, value } : l)))}
            gesture={{
              begin: () => (before = levels.value),
              commit: () => commits.set(commits.value + 1),
              cancel: () => levels.set(before),
            }}
          />
          <div class="msui-form">
            <span class="msui-label">Iso value</span>
            <span class="msui-value msui-num" style="text-align: start;">
              {derive([levels, unit], (ls, u) => levelText(u === 'sigma' ? 'absolute' : 'sigma', ls[0].value, stats))}
            </span>
            <span class="msui-label">Steps</span>
            <span class="msui-value">{derive(commits, String)}</span>
          </div>
        </div>
      );
    }),
};

/**
 * A difference map: a level each side of the mean in its color (what each encloses tinted: above the + level, below
 * the − one), the − level hidden; the unit shared with a second control.
 */
export const DifferenceMap: StoryObj = {
  render: () =>
    story(() => {
      const { stats, histogram } = difference();
      const unit = state<LevelUnit>('sigma');
      const levels = state<readonly IsoLevel[]>([
        { id: 'plus', label: 'Diff (+)', value: stats.mean + 3 * stats.sigma, color: 0x2ca02c },
        { id: 'minus', label: 'Diff (−)', value: stats.mean - 3 * stats.sigma, color: 0xd62728, hidden: true },
      ]);
      const main = density();
      const second = state<readonly IsoLevel[]>([
        { id: 'surface', label: 'Main', value: main.stats.mean + main.stats.sigma, color: 0x3362b2 },
      ]);
      const set = (s: typeof levels) => (id: string, value: number) =>
        s.set(s.value.map((l) => (l.id === id ? { ...l, value } : l)));
      return (
        <div ref={(el: HTMLElement) => onCleanup(installTooltips(el))} class="msui-surface" style={panel}>
          <IsoLevelControl
            title="Diff"
            stats={stats}
            histogram={histogram}
            levels={levels}
            unit={unit}
            onChange={set(levels)}
          />
          <IsoLevelControl
            title="Main"
            stats={main.stats}
            histogram={main.histogram}
            levels={second}
            unit={unit}
            onChange={set(second)}
          />
        </div>
      );
    }),
};

/** Before the values arrive (a streamed map): an empty well; the marker (no color given: the text's) still moves. */
export const NoHistogramYet: StoryObj = {
  render: () =>
    story(() => {
      const { stats } = density();
      const levels = state<readonly IsoLevel[]>([{ id: 'surface', label: 'Surface', value: stats.mean + stats.sigma }]);
      return (
        <div class="msui-surface" style={panel}>
          <IsoLevelControl
            stats={stats}
            levels={levels}
            onChange={(id, value) => levels.set(levels.value.map((l) => (l.id === id ? { ...l, value } : l)))}
          />
        </div>
      );
    }),
};
