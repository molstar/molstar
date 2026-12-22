/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { derive } from '@molstar/core/reactive';
import { Note, story, ThemePair } from '../../../_stories/support.js';
import { onCleanup } from '../../../dom/index.js';
import { state } from '../../../state.js';
import { openMenuBelow } from '../../context-menu/context-menu.js';
import { Segmented } from '../../segmented/segmented.js';
import { installTooltips } from '../../tooltip/tooltip.js';
import { Legend, type LegendItem, type LegendRamp } from '../legend.js';

const meta: Meta = { title: 'Components/Legend' };
export default meta;

const items: LegendItem[] = [
  { label: 'Forest', color: '#2f8f4e' },
  { label: 'Town', color: '#f2b53a', glyph: 'dot' },
  { label: 'Road', color: '#8a93a3', glyph: 'line' },
  { label: 'Not mapped', color: null },
];

const ramp: LegendRamp = {
  caption: 'Elevation',
  lo: 'Low',
  hi: 'High',
  stops: [
    { t: 0, color: '#2c7bb6' },
    { t: 0.5, color: '#ffffbf' },
    { t: 1, color: '#d7191c' },
  ],
};

// The tooltip layer, as a viewer installs it: a cut label (or title) shows whole on hover (legend §2).
const withTooltips = (el: HTMLElement) => onCleanup(installTooltips(el));

// The canvas carries the ink: a theme (`data-msui-theme`) and its base color, as a viewer sets them over its canvas.
const canvas = (background: string) =>
  `display: grid; gap: var(--msui-space-4); width: 240px; color: var(--msui-text); padding: var(--msui-space-4); background: ${background}; --msui-bg: ${background};`;

const On = (theme: 'light' | 'dark', background: string): StoryObj => ({
  render: () =>
    story(() => {
      const shown = state<readonly LegendItem[]>(items);
      return (
        <div data-msui-theme={theme} style={canvas(background)} ref={withTooltips}>
          <Legend title="Land cover" items={shown} />
          <Legend ramps={[ramp]} />
        </div>
      );
    }),
});

/** Items (a swatch, a dot, a line, "no color") and a ramp over a light canvas. */
export const Light: StoryObj = On('light', '#f4f5f7');

/** The same over a dark canvas. */
export const Dark: StoryObj = On('dark', '#1b1d22');

/** A legend's question and its rows: each question colors by its own answers. */
type Question = 'kind' | 'state';

const answers: Readonly<Record<Question, readonly LegendItem[]>> = {
  kind: [
    { id: 'lake', label: 'Lake', color: '#2c7bb6' },
    { id: 'town', label: 'Town', color: '#d7191c', glyph: 'dot' },
    { id: 'edge', label: 'Boundary', color: '#2c7bb6', glyph: 'outline' },
    { id: 'unstated', label: 'Not stated', color: null, glyph: 'hatched' },
    { id: 'long', label: 'A kind named far longer than the legend is wide', color: '#f2b53a' },
  ],
  state: [
    { id: 'open', label: 'Open', color: '#1a9641' },
    { id: 'closed', label: 'Closed', color: '#d7191c', glyph: 'dot' },
    { id: 'planned', label: 'Planned', color: '#1a9641', glyph: 'outline' },
    { id: 'state-unstated', label: 'Not stated', color: null, glyph: 'hatched' },
    { id: 'state-long', label: 'A state named far longer than the legend is wide', color: '#fdae61' },
  ],
};

/** Each question's rows twice (a list longer than a narrow slot). */
const twice = (rows: readonly LegendItem[]) => [
  ...rows,
  ...rows.map((k) => ({ ...k, id: `${k.id}2`, label: `${k.label} 2` })),
];

/**
 * A legend that acts, its state the story's (an app's): the eye, the selection, a menu per entry, a header whose
 * question picks the rows (Kind: the kinds; State: the states).
 */
function ActingLegend(props: { answers: Readonly<Record<Question, readonly LegendItem[]>> }) {
  const all = [...props.answers.kind, ...props.answers.state];
  const shown = state<ReadonlySet<string>>(
    new Set(all.map((i) => i.id!).filter((id) => id !== 'town' && id !== 'closed')),
  );
  const question = state<Question>('kind');
  const items = derive(question, (q) => props.answers[q]);
  // the selected entry per question, as an app keeps it
  const picked = state<Readonly<Record<Question, string | undefined>>>({ kind: 'lake', state: 'open' });
  const selected = derive([question, picked], (q, p) => p[q]);
  const toggle = (id: string) => {
    const next = new Set(shown.value);
    if (next.has(id)) next.delete(id);
    else next.add(id);
    shown.set(next);
  };
  return (
    <Legend
      title="Colored by"
      header={
        <Segmented
          label="Question"
          value={question}
          options={[
            { value: 'kind', label: 'Kind' },
            { value: 'state', label: 'State' },
          ]}
        />
      }
      items={items}
      shown={shown}
      toggle={toggle}
      selected={selected}
      select={(id) => picked.set({ ...picked.value, [question.value]: id })}
      menu={(id, anchor, open) =>
        openMenuBelow(
          anchor.closest<HTMLElement>('.msui-root') ?? document.body,
          anchor,
          [
            { id: 'only', label: 'Show only this', run: () => shown.set(new Set([id])) },
            { id: 'all', label: 'Show all', run: () => shown.set(new Set(all.map((i) => i.id!))) },
          ],
          open.onClose,
          { pointer: !open.keyboard },
        )
      }
    />
  );
}

/**
 * A legend that acts: an eye per entry at its end (a hidden one's always shows), the label a button that selects (the
 * selected one bold in the accent), a ⋯ on hover and a right-click for the entry's menu, a header under the title
 * whose question (Kind, State) changes the rows to its answers; the outline and hatched glyphs; a cut label whole on
 * hover. Tab reaches the entries as one stop: ↑ ↓, Enter selects, Space shows or hides, the menu key or Shift+F10 opens
 * the menu. Last, a narrow slot: bounded, the legend scrolls.
 */
export const Acting: StoryObj = {
  render: () =>
    story(() => (
      <div style="display: grid; gap: var(--msui-space-4); padding: var(--msui-space-5);" ref={withTooltips}>
        <Note>
          Hover an entry for its ⋯, a cut label for its whole text; Tab in, then ↑ ↓, Enter, Space, Shift+F10. Pick
          State: the rows are the states.
        </Note>
        <ThemePair>
          {() => (
            <>
              <ActingLegend answers={answers} />
              <div style="width: 200px; height: 120px; display: grid; align-content: start; outline: 1px dashed var(--msui-border);">
                <ActingLegend answers={{ kind: twice(answers.kind), state: twice(answers.state) }} />
              </div>
            </>
          )}
        </ThemePair>
      </div>
    )),
};

/**
 * Counts: each entry says how many it holds, muted at its end in the short form (24.5K); hover a figure for the exact
 * count. An acting entry keeps its count before its ⋯ and eye.
 */
export const Counts: StoryObj = {
  render: () =>
    story(() => (
      <div style="display: grid; gap: var(--msui-space-4); padding: var(--msui-space-5);" ref={withTooltips}>
        <ThemePair>
          {() => (
            <>
              <Legend
                title="Land cover"
                items={[
                  { label: 'Forest', color: '#2f8f4e', count: 24512 },
                  { label: 'Town', color: '#f2b53a', glyph: 'dot', count: 318 },
                  { label: 'Road', color: '#8a93a3', glyph: 'line', count: 1200000 },
                  { label: 'Not mapped', color: null },
                ]}
              />
              <ActingLegend
                answers={{
                  kind: answers.kind.map((k, i) => ({ ...k, count: 1000 * (i + 1) ** 3 })),
                  state: answers.state.map((k, i) => ({ ...k, count: 40 * (i + 1) })),
                }}
              />
            </>
          )}
        </ThemePair>
      </div>
    )),
};

/**
 * Paint (legend §1, paint §1): press an eye and drag down the column: every entry crossed takes the pressed entry's new
 * value, drawn as it goes, set at the release in one call (`setShown`); Escape puts them back. A press without a move is a press.
 */
export const Paint: StoryObj = {
  render: () =>
    story(() => {
      const many: LegendItem[] = Array.from({ length: 8 }, (_, i) => ({
        id: `c${i}`,
        label: `Class ${i + 1}`,
        color: `hsl(${i * 45} 60% 50%)`,
      }));
      const shown = state<ReadonlySet<string>>(new Set(many.slice(0, 5).map((i) => i.id!)));
      return (
        <div style="display: grid; gap: var(--msui-space-4); padding: var(--msui-space-5);" ref={withTooltips}>
          <Note>Press an eye and drag down the eyes: the entries crossed show or hide together at the release.</Note>
          <Legend
            title="Classes"
            items={many}
            shown={shown}
            toggle={(id) => {
              const next = new Set(shown.value);
              if (next.has(id)) next.delete(id);
              else next.add(id);
              shown.set(next);
            }}
            setShown={(ids, show) => {
              const next = new Set(shown.value);
              for (const id of ids) show ? next.add(id) : next.delete(id);
              shown.set(next);
            }}
          />
        </div>
      );
    }),
};
