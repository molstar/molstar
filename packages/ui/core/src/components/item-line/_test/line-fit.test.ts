/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { describe, expect, it } from 'vitest';
import { DefaultLineSizes, LineModel } from '../line-fit.js';
import { fitAt, plainItems, read } from './fit-lines.js';

// A line's fit (item-line §2), headless: widths in, each item's form out; the model refits only when a width or an item
// changes.

const fields = [92, 100, 116, 104, 92];
const base = { compact: false, chip: 0, tools: 4, view: 3, viewMenuBelow: 800 };
const at = (free: number, more: Partial<typeof base> = {}) => {
  const w = { ...base, ...more };
  return fitAt(free, plainItems(w.tools, fields, w.view, w.viewMenuBelow, w.chip), w.compact);
};

/** What the line holds besides the fields (px), at a fit: the tool group, the view, the options' padding, the gaps. */
function fixedAt(fit: 'full' | 'view-menu', w: typeof base = base) {
  const s = DefaultLineSizes;
  const view = fit === 'full' ? 2 * s.pad + w.view * s.button : 2 * s.pad + 72;
  const chip = w.chip > 0 ? w.chip + s.gap : 0;
  return chip + 2 * s.pad + w.tools * s.button + view + 2 * s.pad + 2 * s.gap;
}
const fieldsWidth = (n: number) =>
  fields.slice(0, n).reduce((a, b) => a + b, 0) + Math.max(0, n - 1) * DefaultLineSizes.itemGap;

describe('lineFit', () => {
  it('unknown width: full, every field (headless)', () => {
    expect(at(0)).toMatchObject({ fit: 'full', shown: 5 });
  });

  it('compact: one menu, whatever the width', () => {
    expect(at(1200, { compact: true })).toMatchObject({ fit: 'one-menu', shown: 0 });
  });

  it('full from `viewMenuBelow` of free width up, the view as one menu below it', () => {
    expect(at(800).fit).toBe('full');
    expect(at(799).fit).toBe('view-menu');
    expect(at(1000, { viewMenuBelow: 1001 }).fit).toBe('view-menu');
    expect(at(1000, { viewMenuBelow: 1000 }).fit).toBe('full');
  });

  it('the options shrink first: their fields go under ⋯ by their declared widths, at the exact boundary', () => {
    const edges = 2 * DefaultLineSizes.edge;
    const more = DefaultLineSizes.itemGap + DefaultLineSizes.button;
    const full = { viewMenuBelow: 400 };
    // every field: exactly the room for all five, then one px less leaves the last one out (and the ⋯ in)
    const all = edges + fixedAt('full') + fieldsWidth(5);
    expect(at(all, full)).toMatchObject({ fit: 'full', shown: 5 });
    expect(at(all - 1, full)).toMatchObject({ fit: 'full', shown: 4 });
    // four with the ⋯ beside them
    const four = edges + fixedAt('full') + fieldsWidth(4) + more;
    expect(at(four, full)).toMatchObject({ fit: 'full', shown: 4 });
    expect(at(four - 1, full)).toMatchObject({ fit: 'full', shown: 3 });
    // below `viewMenuBelow` the view's buttons are one menu: the room it frees goes to the fields
    expect(at(700, { viewMenuBelow: 701 })).toMatchObject({ fit: 'view-menu', shown: 4 });
    expect(at(701, { viewMenuBelow: 701 })).toMatchObject({ fit: 'full', shown: 3 });
  });

  it('a line with no room even for the ⋯ beside the tools and the view is one menu', () => {
    const edges = 2 * DefaultLineSizes.edge;
    const least = edges + fixedAt('view-menu') + DefaultLineSizes.button;
    expect(at(least)).toMatchObject({ fit: 'view-menu', shown: 0 });
    expect(at(least - 1)).toMatchObject({ fit: 'one-menu', shown: 0 });
  });

  it('the chip never yields: it takes its room first, the fields give it', () => {
    const without = at(800);
    const withChip = at(800, { chip: 180 });
    expect(withChip.fit).toBe(without.fit);
    expect(withChip.shown).toBeLessThan(without.shown);
  });

  it('empty segments take no room: no view, no tools, every field fits sooner', () => {
    expect(at(600, { view: 0, tools: 0 })).toMatchObject({ fit: 'full', shown: 5 });
  });
});

describe('LineModel', () => {
  it('refits only when a width or an item changes (once a write or a resize, never per frame)', () => {
    const compact = new State(false);
    const model = new LineModel({ compact });
    const items = plainItems(4, fields, 3);
    model.setItems(items);
    model.setFree(1200);
    expect(read(items, model.layout.value)).toMatchObject({ fit: 'full', shown: 5 });
    const fits = model.fits;
    // the same values written again: no refit
    model.setFree(1200);
    model.setItems(plainItems(4, [...fields], 3));
    expect(read(items, model.layout.value)).toMatchObject({ fit: 'full', shown: 5 });
    expect(model.fits).toBe(fits);
    model.setFree(700);
    expect(model.layout.value.fit).toBe('menus');
    compact.set(true);
    expect(model.layout.value.fit).toBe('one-menu');
    expect(model.fits).toBe(fits + 2);
  });
});
