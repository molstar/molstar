/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { story, ThemePair } from '../../../_stories/support.js';
import { onCleanup } from '../../../dom/index.js';
import { installTooltips } from '../../tooltip/tooltip.js';
import { CutMiddle } from '../cut-middle.js';
import { CutLine, CutText } from '../cut-text.js';

const meta: Meta = { title: 'Components/Cut text' };
export default meta;

const Names = [
  '1,204 atoms in chain A of model 1 of entry 7xyz',
  'quarterly-report-final-version-reviewed-2026-12-11.pdf',
  'Projects / Archive / 2026 / Drawings / North elevation',
  'A short name',
];

/** A name and what trails it. */
const Lines = [
  ['Hemoglobin subunit alpha, chain A', '141 residues, heme bound'],
  ['HEM 201', '43 atoms'],
  ['表示構造の解析結果', '3 件'],
  ['שלום עולם זה שם ארוך', 'תיאור'],
] as const;

/** The names at a width: each cut in its middle (its first five characters kept), then at its end. */
function Bench() {
  const width = new State(220);
  return (
    <div
      ref={(el: HTMLElement) => onCleanup(installTooltips(el))}
      style="display: grid; gap: var(--msui-space-2); font-size: var(--msui-text-sm);"
    >
      <label style="display: inline-flex; align-items: center; gap: var(--msui-space-2);">
        Width
        <input
          type="range"
          min="40"
          max="420"
          value={String(width.value)}
          aria-label="Width"
          onInput={(e) => width.set(Number((e.currentTarget as HTMLInputElement).value))}
        />
        <span>{derive(width, (w) => `${w} px`)}</span>
      </label>
      {Names.map((name) => (
        <div style="display: grid; gap: var(--msui-space-1);">
          <div
            style={{ width: derive(width, (w) => `${w}px`), boxShadow: 'inset 0 0 0 1px var(--msui-line)' }}
            data-cut-sample="middle"
          >
            <CutMiddle text={name} keep={5} />
          </div>
          <div
            style={{ width: derive(width, (w) => `${w}px`), boxShadow: 'inset 0 0 0 1px var(--msui-line)' }}
            data-cut-sample="end"
          >
            <CutText text={name} />
          </div>
        </div>
      ))}
      {Lines.map(([name, trails]) => (
        <div
          style={{ width: derive(width, (w) => `${w}px`), boxShadow: 'inset 0 0 0 1px var(--msui-line)' }}
          data-cut-sample="line"
        >
          <CutLine>
            <CutText text={name} part />
            <CutText text={trails} part trails class="msui-muted" />
          </CutLine>
        </div>
      ))}
    </div>
  );
}

/**
 * A middle cut (`CutMiddle`, styles §10): the longest head and tail that fit around "…", measured on a
 * canvas, its first five characters kept whole; under each, the end cut (after a whole word). Last, names
 * with what trails them.
 *
 * Try: drag the width; hover a cut name.
 *
 * What should happen: each upper line keeps its start and its end ("1,204 atom…entry 7xyz"), the lower one its
 * first whole words; a trailing text goes before its name is cut; a name that fits is never cut. Hovering a cut name shows it whole; one that fits shows no tip.
 */
export const Middle: StoryObj = {
  render: () => story(() => <ThemePair>{() => <Bench />}</ThemePair>),
};
