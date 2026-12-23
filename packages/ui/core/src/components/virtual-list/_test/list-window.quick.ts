/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The quick allocation tier (`test:perf`) of a list window over rows of their own heights (`offsets`): a scroll frame
// within the window (the position offered, the frame's tick, the window's frame over the offsets and its rest re-armed)
// allocates nothing, warm. Rows of one height are the table's case (`table.quick.ts`).

import { quickCase } from '@molstar/test-harness/quick';
import { afterAll, expect, it } from 'vitest';
import { State } from '@molstar/core/reactive';
import { createRoot, DomHost } from '../../../dom/index.js';
import { listWindow } from '../list-window.js';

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
  // 10,000 rows, every tenth taller
  const offsets = new Float64Array(10_001);
  for (let i = 0; i < 10_000; i++) offsets[i + 1] = offsets[i] + (i % 10 === 0 ? 84 + (i % 7) * 8 : 24);
  let scrolls = 0;
  const win = createRoot(() =>
    listWindow({ offsets: new State<ArrayLike<number>>(offsets), onScroll: () => scrolls++ }),
  );
  win.top.offer(50_000);
  runFrame();
  // at rest there: a screenful each way, which a scroll of a few pixels either way stays in
  rest?.();
  DomHost.setTimeout = ignore;
  const range = win.range.value;
  expect(offsets[range.first]).toBeLessThan(50_000);
  // within the window: a few pixels each frame, down and back
  const { r } = quickCase(task, 'list window: scroll frame, rows of their own heights', (i) => {
    win.top.offer(50_000 + (i % 40) * 3);
    runFrame();
  });
  expect(scrolls).toBeGreaterThan(40);
  expect(win.range.value).toBe(range);
  expect(r.bytesPerStep).toBeLessThanOrEqual(1);
});
