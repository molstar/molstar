/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The quick allocation tier (`test:perf`) of the grammar (selection §1, its performance): Shift over 100k shown rows is
// one `set` call and allocates nothing a row beyond the array it passes (no per-row state, no set built). The baseline
// is that array: a header and a slot a row.

import { quickCase } from '@molstar/test-harness/quick';
import { expect, it } from 'vitest';
import { ListSelection, type SelectionPort } from '../list-selection.js';

const N = 100_000;
/** A JavaScript array's header and its slots, in bytes. */
const ArrayBytes = 16 + 8 * N;

it('extend over 100k rows', ({ task }) => {
  const rows = Array.from({ length: N }, (_, i) => `row ${i}`);
  const empty: ReadonlySet<string> = new Set();
  let sets = 0;
  let last: readonly string[] = [];
  const port: SelectionPort<string> = {
    // The selection's state is the app's: a stand-in that never changes.
    value: { value: empty } as SelectionPort<string>['value'],
    set: (keys) => {
      sets++;
      last = keys;
    },
    clear: () => {},
  };
  const list = new ListSelection({ port, rows: () => rows });
  list.click(rows[0]);
  sets = 0;
  // From the first row to the last, or to the one before it: the whole range a step.
  const step = (i: number) => list.extend(rows[N - 1 - (i & 1)]);
  step(0);
  expect(sets).toBe(1);
  expect(last.length).toBe(N);
  const { r } = quickCase(task, 'list selection: extend 100k rows', step, {
    warmSteps: 200,
    steps: 100,
    maxWarmSteps: 2_000,
  });
  expect(r.bytesPerStep).toBeLessThanOrEqual(ArrayBytes + 1_024);
  expect(list.anchor).toBe(rows[0]);
});
