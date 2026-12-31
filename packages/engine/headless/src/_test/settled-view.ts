/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { Vec2 } from '@molstar/core/math/linear-algebra';
import { now } from '@molstar/core/util/now';
import type { Canvas3D } from '@molstar/graphics/canvas3d/canvas3d';
import { until } from '@molstar/test-harness/wait';

/** frames till one asks for nothing more, at most: pipelines, a store's pages, a region grown by what is read back */
const MaxFrames = 20;

/**
 * Draws `canvas`' view with all it wants: its levels made first (`Canvas3D.whenLevelsMade`), then frames till one asks
 * for no more work. For what reads the canvas' own target; an image (`getImageRaw`) waits for the same by itself
 */
export async function drawSettledView(canvas: Canvas3D) {
  const { pending } = canvas.graphics.resources;
  canvas.commit(true);
  if (!(await canvas.whenLevelsMade({ maxMs: 120_000 }))) throw new Error('the levels the view wants not made');
  let time: number = now();
  for (let i = 0, tracked = -1; tracked !== pending.trackedCount; ++i) {
    if (i === MaxFrames) throw new Error(`the view still asks for work after ${MaxFrames} frames`);
    tracked = pending.trackedCount;
    canvas.commit(true);
    canvas.requestDraw();
    canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
    await pending.whenReady();
  }
}

/** What is at `point` (`Canvas3D.identify`) once its read is back; throws where it never is, for a test to see */
export async function identifyRead(canvas: Canvas3D, point: Vec2) {
  const { graphics } = canvas;
  const read = await until(
    async () => {
      const hit = canvas.identify(point);
      if (hit !== 'pending') return { hit };
      // the pick's own programs, then its read
      await graphics.resources.pending.whenReady();
      await graphics.waitForGpuCommandsComplete();
      return false;
    },
    { timeout: 60_000, message: `the pick at ${point} never read back` },
  );
  return read.hit;
}
