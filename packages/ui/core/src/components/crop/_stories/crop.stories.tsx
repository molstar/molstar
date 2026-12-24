/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { derive } from '@molstar/core/reactive';
import { story } from '../../../_stories/support.js';
import { type CropBox, cropPixels, WholeBox } from '../../../picture/crop-box.js';
import { NamedSizes, printPixels } from '../../../picture/size.js';
import { state } from '../../../state.js';
import { ChoiceRow } from '../../field/choice-row.js';
import { FactList, FactRow } from '../../field/fact-row.js';
import { FormGroup } from '../../field/row.js';
import { Crop } from '../crop.js';

const meta: Meta = { title: 'Components/Crop' };
export default meta;

/** A picture of an app's own: hills under a sky. */
function Hills() {
  return (
    <svg viewBox="0 0 320 180" preserveAspectRatio="none" style="display: block; width: 100%; height: 100%">
      <rect width="320" height="180" fill="#9cc4e4" />
      <circle cx="244" cy="46" r="18" fill="#f9d56e" />
      <path d="M0 120 Q70 60 150 116 T320 96 V180 H0Z" fill="#6a8d73" />
      <path d="M0 150 Q90 110 190 148 T320 138 V180 H0Z" fill="#39554a" />
    </svg>
  );
}

const Sizes = [
  ...NamedSizes,
  {
    id: 'print',
    label: 'Print, 150 × 100 mm at 300 DPI',
    ...printPixels({ width: 150, height: 100, unit: 'mm', dpi: 300 }),
  },
] as const;

/**
 * A picture cropped before it is saved: drag to draw the box, its edges and corners to resize it, inside to move it; by
 * keys, Alt and an arrow begins one, arrows move it, Shift goes ten pixels, Delete clears it. Escape in a drag gives the
 * box back. The box is kept in fractions: another size keeps it.
 */
export const Picture: StoryObj = {
  render: () =>
    story(() => {
      const box = state<CropBox | undefined>({ x: 0.55, y: 0.08, width: 0.38, height: 0.56 });
      const picked = state<string>('hd');
      const size = derive(picked, (id) => Sizes.find((s) => s.id === id)!);
      const cropped = derive([box, size], (b, s) => {
        const r = cropPixels(b ?? WholeBox, s);
        return `${r.width} × ${r.height} px`;
      });
      return (
        <div
          class="msui-block"
          style="width: 320px; margin: var(--msui-space-4); display: grid; gap: var(--msui-space-2)"
        >
          <Crop
            value={box}
            onChange={(b) => box.set(b)}
            size={size}
            minSide={32}
            style={derive(size, (s) => `aspect-ratio: ${s.width} / ${s.height}; width: 100%`)}
          >
            <Hills />
          </Crop>
          <FormGroup>
            <ChoiceRow
              inset
              label="Size"
              options={Sizes.map((s) => [s.id, s.label] as const)}
              value={picked}
              onChange={(v) => picked.set(v)}
            />
          </FormGroup>
          <FactList>
            <FactRow label="Saved" value={cropped} />
          </FactList>
        </div>
      );
    }),
};
