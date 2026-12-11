/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { afterEach, describe, expect, it, vi } from 'vitest';
import {
  type LineWidths,
  LineSizes,
  lineFit,
  plainItems,
  ToolbarLineModel,
  ToolbarLineViewMenuBelow,
} from '../toolbar-line-model.js';

// The toolbar line's fit (stage §3.2), headless: widths in, a fit out; the model refits only when a width or an item
// changes.

const fields = [92, 100, 116, 104, 92];
const base = {
  free: 1200,
  compact: false,
  chip: 0,
  tools: 4,
  options: fields,
  view: 3,
  viewMenuBelow: ToolbarLineViewMenuBelow,
} satisfies LineWidths;
const at = (free: number, more: Partial<LineWidths> = {}) => lineFit({ ...base, ...more, free });

/** What the line holds besides the fields (px), at a fit: the tool group, the view, the options' padding, the gaps. */
function fixedAt(fit: 'full' | 'view-menu', w: typeof base = base) {
  const s = LineSizes;
  const view = fit === 'full' ? 2 * s.pad + w.view * s.button : 2 * s.pad + s.viewMenu;
  const chip = w.chip > 0 ? w.chip + s.gap : 0;
  return chip + 2 * s.pad + w.tools * s.button + view + 2 * s.pad + 2 * s.gap;
}
const fieldsWidth = (n: number) =>
  fields.slice(0, n).reduce((a, b) => a + b, 0) + Math.max(0, n - 1) * LineSizes.fieldGap;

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
    const edges = 2 * LineSizes.edge;
    const more = LineSizes.fieldGap + LineSizes.more;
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
    const edges = 2 * LineSizes.edge;
    const least = edges + fixedAt('view-menu') + LineSizes.more;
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
    expect(at(600, { view: 0, tools: 0 })).toMatchObject({ fit: 'view-menu', shown: 5 });
  });
});

describe('ToolbarLineModel', () => {
  it('refits only when a width or an item changes (once a write or a resize, never per frame)', () => {
    const compact = new State(false);
    const model = new ToolbarLineModel({ compact });
    model.setItems(plainItems(4, fields, 3));
    model.setFree(1200);
    expect(model.layout.value).toMatchObject({ fit: 'full', shown: 5 });
    const fits = model.fits;
    // the same values written again: no refit
    model.setFree(1200);
    model.setItems(plainItems(4, [...fields], 3));
    expect(model.layout.value).toMatchObject({ fit: 'full', shown: 5 });
    expect(model.fits).toBe(fits);
    model.setFree(700);
    expect(model.layout.value.fit).toBe('view-menu');
    compact.set(true);
    expect(model.layout.value.fit).toBe('one-menu');
    expect(model.fits).toBe(fits + 2);
  });

  it('takes the app’s `viewMenuBelow`', () => {
    const model = new ToolbarLineModel({ compact: new State(false), viewMenuBelow: 1000 });
    model.setItems(plainItems(4, fields, 3));
    model.setFree(900);
    expect(model.layout.value.fit).toBe('view-menu');
  });
});

describe('the idle hide', () => {
  afterEach(() => {
    vi.useRealTimers();
  });
  const made = (idleHideMs?: number) =>
    new ToolbarLineModel({ compact: new State(false), ...(idleHideMs === undefined ? {} : { idleHideMs }) });

  it('off by default: never idle', () => {
    vi.useFakeTimers();
    const model = made();
    vi.advanceTimersByTime(60_000);
    expect(model.idle.value).toBe(false);
    model.dispose();
  });

  it('idle after `idleHideMs` (at most a quarter more) with no activity; activity shows it and starts the wait over', () => {
    vi.useFakeTimers();
    const model = made(3000);
    vi.advanceTimersByTime(2999);
    expect(model.idle.value).toBe(false);
    vi.advanceTimersByTime(3750 - 2999);
    expect(model.idle.value).toBe(true);
    model.activity();
    expect(model.idle.value).toBe(false);
    // moves keep it shown: each restarts the wait (the timer waits the rest, one timer at a time)
    for (let i = 0; i < 5; i++) {
      vi.advanceTimersByTime(2000);
      model.activity();
    }
    expect(model.idle.value).toBe(false);
    expect(vi.getTimerCount()).toBe(1);
    // a move between ticks: idle no sooner than `idleHideMs` after it, no later than a quarter more
    vi.advanceTimersByTime(100);
    model.activity();
    vi.advanceTimersByTime(2999);
    expect(model.idle.value).toBe(false);
    vi.advanceTimersByTime(3750 - 2999);
    expect(model.idle.value).toBe(true);
    model.dispose();
  });

  it('never under reduced motion: shown at once, the wait stopped; back on, the wait again', () => {
    vi.useFakeTimers();
    const model = made(1000);
    vi.advanceTimersByTime(1250);
    expect(model.idle.value).toBe(true);
    model.setReducedMotion(true);
    expect(model.idle.value).toBe(false);
    vi.advanceTimersByTime(10_000);
    expect(model.idle.value).toBe(false);
    model.setReducedMotion(false);
    vi.advanceTimersByTime(1250);
    expect(model.idle.value).toBe(true);
    model.dispose();
    expect(vi.getTimerCount()).toBe(0);
  });
});

describe('lineFit with no options', () => {
  it('reaches one menu when the tools and the view do not fit (no fields is no room)', () => {
    const none = { options: [] as number[] };
    const s = LineSizes;
    const least = 2 * s.edge + 2 * s.pad + base.tools * s.button + 2 * s.pad + s.viewMenu + s.gap;
    expect(at(least, none)).toMatchObject({ fit: 'view-menu', shown: 0 });
    expect(at(least - 1, none)).toMatchObject({ fit: 'one-menu', shown: 0 });
    expect(at(200, { options: [], view: 0, tools: 12 })).toMatchObject({ fit: 'one-menu', shown: 0 });
  });
});
