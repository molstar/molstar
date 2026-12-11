/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { type Child, onCleanup } from '../../../dom/index.js';
import { Heading, Note, story, ThemePair } from '../../../_stories/support.js';
import { state } from '../../../state.js';
import { installTooltips } from '../../tooltip/tooltip.js';
import { type TabItem, TabStrip } from '../tabs.js';

const meta: Meta = { title: 'Components/Tabs' };
export default meta;

/** A surface with tooltips, `width` wide: what each strip is in. */
function Panel(props: { width?: number | ReadonlyState<string>; children: Child }) {
  const width = typeof props.width === 'object' ? props.width : `${props.width ?? 360}px`;
  return (
    <div
      ref={(el: HTMLElement) => onCleanup(installTooltips(el))}
      class="msui-surface"
      style={{ display: 'grid', width, 'border-radius': 'var(--msui-radius-lg)', overflow: 'hidden' }}
    >
      {props.children}
    </div>
  );
}

/** A panel's body: what a tab shows, a line saying when it was built (a kept panel is built once). */
function Body(props: { label: string }) {
  const at = new Date().toLocaleTimeString();
  return (
    <div style="display: grid; gap: var(--msui-space-2); padding: var(--msui-space-3); min-height: 96px;">
      <strong>{props.label}</strong>
      <span style="color: var(--msui-text-muted);">{`Built at ${at}; kept while another tab shows.`}</span>
      <input aria-label={`${props.label} notes`} placeholder="A draft here stays when the tab changes" />
    </div>
  );
}

const worded: TabItem[] = [
  { id: 'summary', label: 'Summary' },
  { id: 'details', label: 'Details' },
  { id: 'history', label: 'History' },
  { id: 'export', label: 'Export', disabled: 'Nothing to export yet' },
];

/**
 * Worded tabs: the selected one in the ink with an accent line under it. Tab reaches the selected tab; ← → Home End
 * move, Enter or Space selects. Export is disabled: reached, never selected, its reason in its tip. Type in a panel,
 * switch away and back: the draft stays (a panel is built once, then kept).
 */
export const Worded: StoryObj = {
  render: () =>
    story(() => (
      <ThemePair>
        {() => {
          const value = state('summary');
          const label = (id: string) => worded.find((t) => t.id === id)?.label ?? id;
          return (
            <Panel>
              <TabStrip tabs={worded} value={value} aria-label="Record" panel={(id) => <Body label={label(id)} />} />
            </Panel>
          );
        }}
      </ThemePair>
    )),
};

const icons: TabItem[] = [
  { id: 'shapes', label: 'Shapes', icon: 'box' },
  { id: 'surfaces', label: 'Surfaces', icon: 'cloud' },
  { id: 'lines', label: 'Lines', icon: 'line-squiggle' },
  { id: 'points', label: 'Points', icon: 'circle' },
];

/** Icon-only tabs: each a square, its label its name and its tip (hover one). */
export const IconOnly: StoryObj = {
  name: 'Icon only',
  render: () =>
    story(() => (
      <ThemePair>
        {() => {
          const value = state('surfaces');
          const label = (id: string) => icons.find((t) => t.id === id)?.label ?? id;
          return (
            <Panel width={240}>
              <TabStrip
                tabs={icons}
                value={value}
                iconOnly
                aria-label="Drawing"
                panel={(id) => <Body label={label(id)} />}
              />
            </Panel>
          );
        }}
      </ThemePair>
    )),
};

const sections = ['General', 'Layout', 'Colors', 'Labels', 'Camera', 'Lighting', 'Export', 'Advanced'];

/**
 * Eight tabs, two hidden (Colors, Export; the switches show them), at a width you set (200–600 px): with `menu` the tabs
 * that do not fit go behind "More tabs" at the strip's end, in their order, the selected one never; with `select` the
 * whole strip is one select below the width of its tabs. Hiding the selected tab selects the first shown one.
 */
export const Overflow: StoryObj = {
  render: () =>
    story(() => {
      const width = state(360);
      const colors = state(true);
      const exporting = state(true);
      const tabs: TabItem[] = sections.map((label) => ({
        id: label.toLowerCase(),
        label,
        ...(label === 'Colors' ? { hidden: colors } : label === 'Export' ? { hidden: exporting } : {}),
      }));
      const px = derive(width, (w) => `${w}px`);
      const strip = (overflow: 'menu' | 'select') => {
        const value = state('general');
        return (
          <Panel width={px}>
            <TabStrip
              tabs={tabs}
              value={value}
              overflow={overflow}
              aria-label={`Settings (${overflow})`}
              panel={(id) => <Body label={sections.find((s) => s.toLowerCase() === id) ?? id} />}
            />
          </Panel>
        );
      };
      return (
        <div style="display: grid; gap: var(--msui-space-3); padding: var(--msui-space-4); justify-items: start;">
          <label style="display: flex; gap: var(--msui-space-2); align-items: center;">
            <span>Width</span>
            <input
              type="range"
              min="200"
              max="600"
              step="10"
              value={String(width.value)}
              onInput={(e: Event) => width.set(Number((e.target as HTMLInputElement).value))}
            />
            <span>{derive(width, (w) => `${w} px`)}</span>
          </label>
          <label style="display: flex; gap: var(--msui-space-2); align-items: center;">
            <input
              type="checkbox"
              checked={derive(colors, (h) => !h)}
              onChange={(e: Event) => colors.set(!(e.target as HTMLInputElement).checked)}
            />
            <span>Show Colors</span>
          </label>
          <label style="display: flex; gap: var(--msui-space-2); align-items: center;">
            <input
              type="checkbox"
              checked={derive(exporting, (h) => !h)}
              onChange={(e: Event) => exporting.set(!(e.target as HTMLInputElement).checked)}
            />
            <span>Show Export</span>
          </label>
          <Heading>Menu</Heading>
          <Note>The tabs that do not fit behind “More tabs”.</Note>
          {strip('menu')}
          <Heading>Select</Heading>
          <Note>Below the width of its tabs, one select.</Note>
          {strip('select')}
        </div>
      );
    }),
};
