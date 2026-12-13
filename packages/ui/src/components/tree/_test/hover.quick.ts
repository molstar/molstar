/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The quick allocation tier (`test:perf`) of a tree's hovered row (tree §1): a pointer moving over the same row (its
// parts, one `pointerover` each) writes nothing and allocates nothing, warm. The row is a stand-in (a DOM's `closest`
// and attribute reads are the browser's, not this code's).

import { State } from '@molstar/core/reactive';
import { quickCase } from '@molstar/test-harness/quick';
import { expect, it } from 'vitest';
import { type HoverTarget, RowHover } from '../hover.js';

it('pointer over the same row', ({ task }) => {
  const key = 'row 7';
  const row = { getAttribute: (name: string) => (name === 'data-tree-key' ? key : null) };
  const parts: HoverTarget[] = [{ closest: () => row }, { closest: () => row }, { closest: () => row }];
  const hovered = new State<string | undefined>(undefined);
  let writes = 0;
  hovered.listen(() => writes++);
  const hover = new RowHover(hovered);
  hover.over(parts[0]);
  expect(writes).toBe(1);
  const { r } = quickCase(task, 'tree hover: over the same row', (i) => hover.over(parts[i % 3]));
  expect(writes).toBe(1);
  expect(r.bytesPerStep).toBeLessThanOrEqual(8);
});
