/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The canary of the allocation guard (`@molstar/test-harness/quick`, dom § Tests: canaries), in the quick allocation
// tier (`pnpm -C packages/ui/core test:perf`, under its flags and baseline): the guard's verdict, not only its reading. A frame
// of the runtime that allocates on purpose (one object of eight small integers its watch renders, 88 bytes), measured
// as the case `canary: quiet frame` (its baseline row 0, read from the tier's baseline file, the update flag off), is
// failed by the guard; the same frame allocating nothing passes as that case, its control seen. Why: a guard blind to
// allocation, a baseline not read or a comparison turned around passes every case.

import { quickCase } from '@molstar/test-harness/quick';
import { expect, inject, it } from 'vitest';
import { FrameState, flushFrame } from '../../dom/frame.js';
import { createRoot } from '../../dom/scope.js';
import { watch } from '../../dom/watch.js';

/** The value the last render read (from 1): what the renders write, so nothing is optimized away; a small integer. */
let out = 0;
const held: object[] = [{}];

/** A frame state watched, offered a new value a step, then the frame's tick; `allocate`: its render keeps an object. */
function frame(allocate: boolean): (i: number) => void {
  const f = new FrameState(0);
  createRoot(() =>
    watch([f], () => {
      const v = f.value;
      out = v;
      if (allocate) held[0] = { a: v, b: v, c: v, d: v, e: v, f: v, g: v, h: v };
    }),
  );
  return (i) => {
    f.offer((i & 0xffff) + 1);
    flushFrame();
  };
}

const Id = 'canary: quiet frame';

it('a frame that allocates on purpose: the guard fails it against the baseline of 0 it read', () => {
  expect(inject('perfUpdate'), 'the update flag is on: no case is held to its baseline').toBe(false);
  expect(inject('perfBaseline')[Id], `the baseline file has no row for ${Id}`).toBe(0);
  // a task of its own: the planted reading never reaches the report, nor the baseline written under `--update`
  const task = { meta: {} };
  expect(() => quickCase(task, Id, frame(true), { control: false, why: 'the canary of the verdict' })).toThrow(
    /allocates more than its baseline of 0 B a step/,
  );
});

it('the same frame allocating nothing: held to its baseline of 0, its control seen', ({ task }) => {
  const { r } = quickCase(task, Id, frame(false));
  expect(out).toBeGreaterThan(0);
  expect(r.bytesPerStep).toBeLessThan(1);
});
