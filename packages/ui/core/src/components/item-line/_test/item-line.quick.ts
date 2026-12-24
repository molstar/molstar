/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The quick allocation tier (`test:perf`) of a line of items (item-line §2): a pointer frame over the stage (the hover
// label's move and the frame that places it, and the stage's idle view hearing the move) allocates nothing warm, and the
// line does not refit: its fit is measured once a write or a resize, never per frame; a resize refits and allocates
// nothing while the items keep their forms. The label and its layer are stand-ins.

import { quickCase } from '@molstar/test-harness/quick';
import { State } from '@molstar/core/reactive';
import { expect, it } from 'vitest';
import { createRoot, DomHost } from '../../../dom/index.js';
import { type FollowedLabel, type FollowedLayer, HoverFollower } from '../../hover-label/hover-label.js';
import { idleChrome } from '../../../stage/stage-idle.js';
import { StageModel } from '../../../stage/stage-model.js';
import { LineModel } from '../line-fit.js';
import { plainItems } from './fit-lines.js';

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
  const line = new LineModel({ compact: new State(false) });
  const stage = new StageModel({ idleMs: 60_000 });
  stage.setMayIdle(true);
  line.setItems(plainItems(4, [92, 100, 116, 104, 92], 3));
  line.setFree(1040);
  let follower!: HoverFollower;
  createRoot(() => {
    follower = new HoverFollower(label, () => layer, false, 'out');
  });
  follower.setContent(true);
  // the stage's idle view: its move handler, as the stage's root hears a move (the ink holds what the pointer is over)
  const heard = new Map<string, (e: unknown) => void>();
  const node = { nodeType: 1 };
  const root = {
    ownerDocument: { defaultView: { addEventListener() {}, removeEventListener() {} }, body: {}, documentElement: {} },
    addEventListener: (type: string, fn: (e: unknown) => void) => heard.set(type, fn),
    removeEventListener() {},
    hasAttribute: () => false,
    getAttribute: () => null,
    setAttribute() {},
    removeAttribute() {},
    getRootNode: () => ({ querySelector: () => null }),
  };
  const ink = { contains: (n: unknown) => n === node, querySelector: () => null };
  const disposeIdle = createRoot((dispose) => {
    idleChrome(root as unknown as HTMLElement, ink as unknown as HTMLElement, stage);
    return dispose;
  });
  const moved = heard.get('pointermove')!;
  const move = { pointerType: 'mouse', target: node, buttons: 0 };
  const fit = line.layout.value;
  const fits = line.fits;
  let reads = 0;
  const { r } = quickCase(task, 'item line: pointerFrame', (i) => {
    follower.move(100 + (i % 1100), 100 + (i % 700), false, true);
    moved(move);
    runFrame();
    if (line.layout.value === fit) reads++;
  });
  expect(r.bytesPerStep).toBeLessThan(1);
  expect(writes).toBeGreaterThan(0);
  expect(reads).toBeGreaterThan(0);
  expect(line.fits).toBe(fits);
  expect(stage.idle.value).toBe(false);
  disposeIdle();
  line.dispose();
  stage.dispose();
});

it('resize', ({ task }) => {
  // a splitter dragged across the line: its free width a new number each step, its items' forms the same (a fit that
  // changes copies its value out once: a layout write, not a frame)
  const line = new LineModel({ compact: new State(false) });
  line.setItems(plainItems(4, [92, 100, 116, 104, 92], 3));
  line.setFree(1100);
  const fit = line.layout.value;
  const fits = line.fits;
  const { r } = quickCase(task, 'item line: resize', (i) => {
    line.setFree(1100 + (i % 400));
  });
  expect(r.bytesPerStep).toBeLessThan(1);
  expect(line.fits).toBeGreaterThan(fits);
  expect(line.layout.value).toBe(fit);
  line.dispose();
});
