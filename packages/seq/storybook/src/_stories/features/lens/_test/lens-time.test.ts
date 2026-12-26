/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a lens adds to a pointer's move (the viewer's _spec, Lenses): the move given to it and its frame, a cell a move,
// 35,000 residues and four pins included. The first view is laid out by none of it.

import { isBounded, itWithin } from '@molstar/test-harness/timing';
import { describe, expect } from 'vitest';
import { cellPoint } from '../../selection/compose.js';
import { openLens } from './lens-work.js';

const Moves = 300;

describe('a lens’s move within its time', () => {
  for (const [n, pins] of [
    [400, 0],
    [35_000, 4],
  ] as const)
    itWithin(`${n} residues, ${pins} pins: a median of at most 0.4 ms a move, p99 2 ms`, async (within) => {
      const b = await openLens(n, pins);
      const step = Math.max(1, Math.floor(n / 1000));
      const points = Array.from({ length: Moves }, (_, i) => cellPoint(b.viewer, 0, 3, (n >> 3) + i * step));
      const layouts = b.viewer.counts.layouts;
      const times: number[] = [];
      const pass = () => {
        times.length = 0;
        for (const [x, y] of points) {
          const t0 = performance.now();
          b.viewer.input.move(x, y);
          b.lenses.follower.value.viewer.draw();
          for (const p of b.lenses.pins.value) p.viewer.draw();
          times.push(performance.now() - t0);
          b.viewer.draw();
        }
      };
      pass();
      pass();
      times.sort((p, q) => p - q);
      const [median, p99] = [times[Moves >> 1], times[Math.floor(Moves * 0.99)]];
      if (isBounded(within)) {
        expect(median).toBeLessThanOrEqual(0.4);
        expect(p99).toBeLessThanOrEqual(2);
      }
      expect(b.viewer.counts.layouts).toBe(layouts);
      b.end();
    });
});
