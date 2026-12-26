/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A lens under the pointer (the viewer's _spec, Lenses): where the pointer is on the same cell, the first view, the lens
// and a pin drawn again allocate nothing (the pointer's own hit, with no lens too, is the input's); a move to the next
// cell lays the lens's window out again, bounded, and nothing of the first. By hand, never in CI:
// `npx vitest run -c packages/seq/storybook/vitest.perf.config.ts lens`.

import { quickCase } from '@molstar/test-harness/quick';
import { describe, expect, inject, it } from 'vitest';
import { cellPoint } from '../../selection/compose.js';
import { openLens } from './lens-work.js';

/** What a cell crossed makes: its window, laid out again, and the hover carried (14.4 kB), bytes. */
const MoveBytes = 16_000;
/** And its tracks read, with the values on: a line a track (2.8 kB), bytes. */
const ReadBytes = 5_000;

describe('a lens under the pointer', () => {
  it('on the same cell: nothing', async ({ task }) => {
    const b = await openLens(300, 1, true);
    const { hover } = b.viewer;
    const told = [hover.version.value, b.lenses.follower.value.viewer.hover.version.value];
    const [x, y] = cellPoint(b.viewer, 0, 3, 150);
    b.viewer.input.move(x - 0.5, y);
    b.viewer.input.move(x + 0.5, y);
    expect([hover.version.value, b.lenses.follower.value.viewer.hover.version.value]).toEqual(told);
    const { r } = quickCase(task, 'lens: the pointer on the same cell', b.draw, {});
    expect(b.lenses.follower.value.shown.value).toBeDefined();
    b.end();
    expect(r.bytesPerStep, r.note).toBeLessThanOrEqual(inject('perfThreshold'));
  });

  it.for([
    { values: false, bound: MoveBytes },
    { values: true, bound: MoveBytes + ReadBytes },
  ])('to the next cell: its window, bounded (its values: $values)', async ({ values, bound }, { task }) => {
    const b = await openLens(300, 1, values);
    const points = Array.from({ length: 64 }, (_, i) => cellPoint(b.viewer, 0, 3, 100 + (i < 32 ? i : 64 - i)));
    const layouts = b.viewer.counts.layouts;
    let k = 0;
    const step = () => {
      const [x, y] = points[(k = (k + 1) & 63)];
      b.viewer.input.move(x, y);
      b.draw();
    };
    const { r } = quickCase(task, `lens: to the next cell${values ? ', values' : ''}`, step, {});
    expect(b.viewer.counts.layouts).toBe(layouts);
    b.end();
    expect(r.bytesPerStep, r.note).toBeLessThanOrEqual(bound);
  });
});
