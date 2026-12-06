/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The quick allocation tier (`test:perf`) of a grouped list's scroll (list §4): a scroll frame within the window (the
// position offered, the frame's tick, `listWindow`'s own frame and its rest re-armed, the column's window placed: the
// whole of `listScroll`, what the list runs a frame) allocates nothing, warm. A head sticks by its style, not by a
// frame's work; a frame that moves the window lays out rows, which is not this case.

import { quickCase } from '@molstar/test-harness/quick';
import { afterAll, expect, it } from 'vitest';
import { createRoot, DomHost } from '../../../dom/index.js';
import { ListLayout } from '../list-layout.js';
import { listScroll } from '../scroll.js';

const host = { raf: DomHost.requestAnimationFrame, set: DomHost.setTimeout, clear: DomHost.clearTimeout };
let tick: ((t: number) => void) | undefined;
DomHost.requestAnimationFrame = (f) => {
  tick = f;
};
// the rest's timer re-armed each frame: a stand-in handle (Node's timers are its own objects, not the list's)
DomHost.setTimeout = () => 1;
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

it('scroll frame', ({ task }) => {
  // 20 groups of 500 rows, every tenth row's body open
  const layout = new ListLayout();
  layout.build({
    groups: 20,
    rows: () => 500,
    folded: () => false,
    opened: (_g, r) => r % 10 === 0,
    headHeight: 24,
    rowHeight: 24,
    detailHeight: (g, r) => 60 + ((g + r) % 7) * 8,
  });
  let moves = 0;
  let scrolls = 0;
  const win = createRoot(() =>
    listScroll({
      layout,
      ahead: 192,
      onScroll: () => scrolls++,
      onMove: () => moves++,
    }),
  );
  win.top.offer(50_000);
  runFrame();
  const { first, last } = layout;
  expect(layout.offsets[first]).toBeLessThan(50_000);
  const at = moves;
  // within the window: a few pixels each frame, down and back
  const { r } = quickCase(task, 'grouped list: scroll frame', (i) => {
    win.top.offer(50_000 + (i % 40) * 3);
    runFrame();
  });
  expect(moves).toBe(at);
  expect(scrolls).toBeGreaterThan(40);
  expect([layout.first, layout.last]).toEqual([first, last]);
  expect(r.bytesPerStep).toBeLessThanOrEqual(1);
});
