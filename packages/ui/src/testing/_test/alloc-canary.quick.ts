/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The canary of the allocation guard (`@molstar/test-harness/quick`, dom § Tests: canaries), in the quick allocation
// tier (`pnpm -C packages/ui test:perf`, under its flags and baseline): a frame of the runtime that allocates on purpose
// (one object of eight small integers its watch renders, 88 bytes) must read as more than a baseline of 0 allows, and
// the same frame allocating nothing must pass as a case held to its baseline of 0. Why: a guard blind to allocation
// passes every baseline, and a change to the tier's flags or its reading is seen here first.

import { allowance, LEAK_BYTES, measureBytesPerStep, quickCase } from '@molstar/test-harness/quick';
import { expect, inject, it } from 'vitest';
import { FrameState, flushFrame } from '../../dom/frame.js';
import { createRoot } from '../../dom/scope.js';
import { watch } from '../../dom/watch.js';

/** What the renders write to, so nothing they compute is optimized away; kept a small integer (no number boxed). */
let out = 0;
const held: object[] = [{}];

/** A frame state watched, offered a new value a step, then the frame's tick; `allocate`: its render keeps an object. */
function frame(allocate: boolean): (i: number) => void {
  const f = new FrameState(0);
  createRoot(() =>
    watch([f], () => {
      const v = f.value;
      out = (out + v) & 0xffff;
      if (allocate) held[0] = { a: v, b: v, c: v, d: v, e: v, f: v, g: v, h: v };
    }),
  );
  return (i) => {
    f.offer((i & 0xffff) + 1);
    flushFrame();
  };
}

it('a frame that allocates on purpose: the guard reads it, over what a baseline of 0 allows', () => {
  const r = measureBytesPerStep(frame(true));
  expect(r.bytesPerStep, r.note).toBeGreaterThan(allowance(0, inject('perfThreshold')));
  expect(r.bytesPerStep, r.note).toBeGreaterThan(0.75 * LEAK_BYTES);
});

it('the same frame allocating nothing: held to its baseline of 0, its control seen', ({ task }) => {
  quickCase(task, 'canary: quiet frame', frame(false));
  expect(out).not.toBe(0.5);
});
