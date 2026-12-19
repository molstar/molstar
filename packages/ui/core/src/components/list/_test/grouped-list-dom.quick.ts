// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The quick allocation tier (`test:perf`) of a grouped list's layout (list §4), on jsdom: a window move (a jump between
// two far places of 100 groups of 1,000 rows: the rows made and dropped, the layout's maps kept and cleared) and a body
// resized (a keystroke growing a field: the offsets after it moved in place, no column built, the rows below placed
// anew). jsdom's elements and its style writes (a row's transform parsed, about 3 kB each) are most of the bytes: each
// case is a guard read against its baseline, with fewer, shorter windows than the tier's (a step is milliseconds).

import { quickCase } from '@molstar/test-harness/quick';
import { expect, it } from 'vitest';
import { state } from '../../../state.js';
import type { GroupedListHandle } from '../grouped-list.js';
import { fakeResizeObserver, mountList } from './mount.js';

/** A step takes milliseconds on jsdom: a short warm-up and windows. */
const Short = { warmSteps: 200, steps: 100, maxWarmSteps: 2_000 };
const spec: Record<string, number> = {};
for (let g = 0; g < 100; g++) spec[`g${g}`] = 1000;

it('window move', ({ task }) => {
  let handle!: GroupedListHandle;
  const t = mountList(spec, { ref: (h) => (handle = h) });
  // row 500 of group 10 and of group 80
  const far = ['g10500', 'g80500'];
  const { r } = quickCase(task, 'grouped list: window move', (i) => handle.scrollToRow(far[i % 2]), {
    ...Short,
    control: false,
    why: 'a step makes and drops about seventy rows of jsdom elements: a leak of a control is within their spread',
  });
  expect(t.item(far[1])).not.toBeNull();
  expect(r.bytesPerStep).toBeGreaterThan(0);
  t.dispose();
});

it('body resize', ({ task }) => {
  const sizes = fakeResizeObserver();
  const t = mountList(spec, { opened: state<ReadonlySet<string>>(new Set(['g00'])), detail: () => 'body' });
  const body = t.detail('g00')!;
  const { r } = quickCase(task, 'grouped list: body resize', (i) => sizes.resize(body, 100 + (i % 2) * 20), Short);
  expect(body.isConnected).toBe(true);
  // the rows below it placed anew (jsdom's style writes); building the column a resize was 22.9 MB a step
  expect(r.bytesPerStep).toBeLessThan(400_000);
  t.dispose();
});
