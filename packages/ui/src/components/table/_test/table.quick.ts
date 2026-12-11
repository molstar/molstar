/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The quick allocation tier (`test:perf`) of the table's scroll (table §1): 50,000 rows capped at 1,000, sorted by a
// column; a scroll frame within the window (the position offered, the frame's tick, the window's frame over the sorted
// rows and its rest re-armed: what the table runs a frame) allocates nothing, warm, and sorts nothing again.

import { quickCase } from '@molstar/test-harness/quick';
import { State } from '@molstar/core/reactive';
import { afterAll, expect, it } from 'vitest';
import { createRoot, DomHost } from '../../../dom/index.js';
import { type TableSort, tableModel } from '../table-model.js';

const host = { raf: DomHost.requestAnimationFrame, set: DomHost.setTimeout, clear: DomHost.clearTimeout };
let tick: ((t: number) => void) | undefined;
DomHost.requestAnimationFrame = (f) => {
  tick = f;
};
// the rest's timer re-armed each frame: a stand-in handle; before the case, the last one armed kept, to bring the rest
let rest: (() => void) | undefined;
DomHost.setTimeout = (f) => {
  rest = f;
  return 1;
};
const ignore = () => 1;
DomHost.clearTimeout = () => {};
afterAll(() => {
  DomHost.requestAnimationFrame = host.raf;
  DomHost.setTimeout = host.set;
  DomHost.clearTimeout = host.clear;
});
let now = 0;
const runFrame = () => {
  const f = tick;
  tick = undefined;
  now += 16;
  f?.(now);
};

interface Hit {
  readonly id: number;
  readonly score: number;
}

it('scroll frame', ({ task }) => {
  // a query's 50,000 hits, the first 1,000 of them shown, sorted by score
  const all: Hit[] = Array.from({ length: 50_000 }, (_, i) => ({ id: i, score: (i * 7919) % 1000 }));
  const rows = new State<readonly Hit[]>(all.slice(0, 1000));
  let compared = 0;
  const sort = new State<TableSort | undefined>({ id: 'score', dir: 'desc' });
  let scrolls = 0;
  const model = createRoot(() =>
    tableModel<Hit, number>({
      rows,
      rowKey: (r) => r.id,
      columns: [
        { id: 'id' },
        {
          id: 'score',
          sort: (a, b) => {
            compared++;
            return a.score - b.score;
          },
        },
      ],
      sort,
      onScroll: () => scrolls++,
    }),
  );
  const shown = model.shown.value;
  expect(shown.length).toBe(1000);
  const sorts = compared;
  model.window.top.offer(12_000);
  runFrame();
  // at rest there: a screenful each way, which a scroll of a few pixels either way stays in
  rest?.();
  DomHost.setTimeout = ignore;
  const range = model.range.value;
  // within the window: a few pixels each frame, down and back
  const { r } = quickCase(task, 'table: scroll frame', (i) => {
    model.window.top.offer(12_000 + (i % 40) * 3);
    runFrame();
  });
  expect(scrolls).toBeGreaterThan(40);
  expect(model.range.value).toBe(range);
  expect(model.shown.value).toBe(shown);
  expect(compared).toBe(sorts);
  expect(r.bytesPerStep).toBeLessThanOrEqual(1);
});
