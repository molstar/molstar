/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The quick allocation tier (`test:perf`) of the toolbar line (stage §3.2): a pointer frame over the stage (the hover
// label's move and the frame that places it, and the line's idle wait told of the move) allocates nothing warm, and the
// line does not refit: its fit is measured once a write or a resize, never per frame. The label and its layer are
// stand-ins.

import { quickCase } from '@molstar/test-harness/quick';
import { State } from '@molstar/core/reactive';
import { expect, it } from 'vitest';
import { createRoot, DomHost } from '../../dom/index.js';
import { type FollowedLabel, type FollowedLayer, HoverFollower } from '../hover-label.js';
import { ToolbarLineModel } from '../toolbar-line-model.js';

let tick: ((t: number) => void) | undefined;
DomHost.requestAnimationFrame = (f) => {
  tick = f;
  return 1;
};
let now = 0;
const runFrame = () => {
  const f = tick;
  tick = undefined;
  now += 16;
  f?.(now);
};

let writes = 0;
const rect = { left: 10, top: 20 };
const layer: FollowedLayer = { getBoundingClientRect: () => rect, clientWidth: 1200, clientHeight: 800 };
const label: FollowedLabel = {
  offsetWidth: 140,
  offsetHeight: 40,
  classList: {
    toggle: () => {
      writes++;
      return true;
    },
  },
  style: {
    setProperty: () => {
      writes++;
    },
  },
  setAttribute: () => {
    writes++;
  },
  removeAttribute: () => {
    writes++;
  },
};

it('pointerFrame', ({ task }) => {
  const line = new ToolbarLineModel({ compact: new State(false), idleHideMs: 60_000 });
  line.setItems(4, [92, 100, 116, 104, 92], 3);
  line.setFree(1040);
  let follower!: HoverFollower;
  createRoot(() => {
    follower = new HoverFollower(label, () => layer, false, 'out');
  });
  follower.setContent(true);
  const fit = line.layout.value;
  const fits = line.fits;
  let reads = 0;
  const { r } = quickCase(task, 'toolbar line: pointerFrame', (i) => {
    follower.move(100 + (i % 1100), 100 + (i % 700), false, true);
    line.activity();
    runFrame();
    if (line.layout.value === fit) reads++;
  });
  expect(r.bytesPerStep).toBeLessThan(1);
  expect(writes).toBeGreaterThan(0);
  expect(reads).toBeGreaterThan(0);
  expect(line.fits).toBe(fits);
  expect(line.idle.value).toBe(false);
  line.dispose();
});
