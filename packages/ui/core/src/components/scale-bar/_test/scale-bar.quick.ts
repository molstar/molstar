/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The quick allocation tier (`test:perf`) of a scale bar (scale-bar §1): a zoom's frame, with what the bar says and its
// length followed as its part does, makes no object: the few numbers the states box (16 B each).

import { State } from '@molstar/core/reactive';
import { quickCase } from '@molstar/test-harness/quick';
import { expect, it } from 'vitest';
import { scaleBar } from '../scale-bar-model.js';

it('zoom frame', ({ task }) => {
  // boxed once: a number told again is the host's own
  const told: number[] = [];
  for (let i = 0; i < 64; i++) told.push(0.05 * 1.03 ** i);
  const perPixel = new State<number | undefined>(told[0]);
  const bar = scaleBar({ perPixel });
  let seen = 0;
  const subs = [bar.value.subscribe(() => void seen++), bar.width.subscribe(() => void seen++)];
  const { r } = quickCase(task, 'scale-bar: zoom frame', (i) => perPixel.set(told[i & 63]));
  for (const s of subs) s.unsubscribe();
  expect(seen).toBeGreaterThan(64);
  expect(r.bytesPerStep).toBeLessThanOrEqual(72);
});
