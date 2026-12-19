/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The quick allocation tier (`test:perf`) of a drawing's pan (zoom §1): a pan frame over a drawing of 2,000 nodes (the
// model moved, a drawing told and reading the transform, the view box written into the `<svg>`'s `SVGRect`, number by
// number) allocates nothing, warm. The nodes are not touched: the view box moves them.

import { quickCase } from '@molstar/test-harness/quick';
import { expect, it } from 'vitest';
import { zoomModel } from '../zoom-model.js';

it('pan frame', ({ task }) => {
  // 2,000 nodes on a spiral; their bounds fitted in a 640 × 400 box
  const n = 2000;
  const xy = new Float64Array(2 * n);
  let x0 = Infinity;
  let y0 = Infinity;
  let x1 = -Infinity;
  let y1 = -Infinity;
  for (let i = 0; i < n; i++) {
    const a = i * 0.1;
    const x = (xy[2 * i] = Math.cos(a) * a * 3);
    const y = (xy[2 * i + 1] = Math.sin(a) * a * 2);
    x0 = Math.min(x0, x);
    y0 = Math.min(y0, y);
    x1 = Math.max(x1, x);
    y1 = Math.max(y1, y);
  }
  const model = zoomModel();
  model.fit({ x: x0, y: y0, width: x1 - x0, height: y1 - y0 }, { width: 640, height: 400 });
  model.zoomBy(3);
  // the drawing reads the transform when told (its labels' size); the view box written as the view does
  // (a typed array: a number kept in a closure is a heap number a write)
  const read = new Float64Array(1);
  const rect = { x: 0, y: 0, width: 0, height: 0 };
  const sub = model.transform.subscribe((t) => {
    read[0] += t.k;
    model.writeViewBox(rect);
  });
  const { r } = quickCase(task, 'zoom: pan frame', (i) => model.panBy(i % 2 ? 3 : -3, i % 4 < 2 ? 1 : -1));
  sub.unsubscribe();
  expect(read[0]).toBeGreaterThan(0);
  expect(rect.width).toBeGreaterThan(0);
  // 0 B, within the reading's noise; a heap number a step (16 B) is over it
  expect(r.bytesPerStep).toBeLessThanOrEqual(1);
});
