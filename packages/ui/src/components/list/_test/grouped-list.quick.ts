/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The quick allocation tier (`test:perf`) of a grouped list's scroll (list §4): a scroll frame within the window (the
// position offered, the frame's tick, `listWindow`'s frame over the column's offsets and its rest re-armed: what the
// list runs a frame) allocates nothing, warm. A head sticks by its style, not by a frame's work.

import { quickCase } from '@molstar/test-harness/quick';
import { afterAll, expect, it } from 'vitest';
import { State } from '@molstar/core/reactive';
import { createRoot, DomHost } from '../../../dom/index.js';
import { listWindow } from '../../virtual-list/list-window.js';
import { ListLayout } from '../list-layout.js';

const host = { raf: DomHost.requestAnimationFrame, set: DomHost.setTimeout, clear: DomHost.clearTimeout };
let tick: ((t: number) => void) | undefined;
DomHost.requestAnimationFrame = (f) => {
  tick = f;
};
// the rest's timer re-armed each frame: a stand-in handle (Node's timers are its own objects, not the list's); before
// the case, the last one armed kept, to bring the rest by hand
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
  let scrolls = 0;
  const win = createRoot(() => listWindow({ offsets: new State(layout.column()), onScroll: () => scrolls++ }));
  win.top.offer(50_000);
  runFrame();
  // at rest there: a screenful each way, which a scroll of a few pixels either way stays in
  rest?.();
  DomHost.setTimeout = ignore;
  const range = win.range.value;
  expect(layout.offsets[range.first]).toBeLessThan(50_000);
  // within the window: a few pixels each frame, down and back
  const { r } = quickCase(task, 'grouped list: scroll frame', (i) => {
    win.top.offer(50_000 + (i % 40) * 3);
    runFrame();
  });
  expect(scrolls).toBeGreaterThan(40);
  expect(win.range.value).toBe(range);
  expect(r.bytesPerStep).toBeLessThanOrEqual(1);
});
