/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructPlugin, StructPluginInternals } from '../plugin-types.js';

/** The last frame stays drawn until `until` settles (at most a second): a change made in steps is drawn once whole. */
export function holdFrames(plugin: StructPlugin, until: Promise<unknown>): void {
  (plugin as StructPluginInternals).host.engine.canvas3d?.holdFrames(until);
}

/**
 * A frame of what is made by now, at most `maxMs` waited for: the first of an image refined over many (its lighting, its
 * edges), which a `settle` waits for to the last. At once where the canvas has nothing to draw, or is none.
 */
export function drawnFrame(plugin: StructPlugin, maxMs: number): Promise<void> {
  const { engine } = (plugin as StructPluginInternals).host;
  const { canvas3d } = engine;
  if (!canvas3d || canvas3d.isIdle) return Promise.resolve();
  return new Promise((resolve) => {
    let isFirst = true;
    const done = () => {
      clearTimeout(limit);
      clearInterval(ends);
      drawn.unsubscribe();
      resolve();
    };
    const limit = setTimeout(done, maxMs);
    // it may have drawn all already and turn idle with no other frame, or be disposed: neither is told
    const ends = setInterval(() => {
      if (canvas3d.isIdle || engine.canvas3d !== canvas3d) done();
    }, 16);
    // (told on subscribing too: the frame before)
    const drawn = canvas3d.didDraw.subscribe(() => {
      if (!isFirst) done();
    });
    isFirst = false;
  });
}
