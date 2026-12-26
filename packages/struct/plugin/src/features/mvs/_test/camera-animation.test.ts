/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A step that animates its camera (`include_camera`): where the document says at each time, however few frames the page
// draws (engine `_spec` §1.3).

import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import { Crn, cuedPlugin } from '../../../_test/cued-assets.js';
import type { StructPluginInternals } from '../../../plugin.js';
import { standInCanvasHost } from '../../../testing-canvas.js';
import { part, structure } from './document-kit.js';

const at = (x: number) => ({ target: [0, 0, 0], position: [x, 0, 50], up: [0, 1, 0] });
const story = {
  kind: 'multiple',
  metadata: { version: '1', timestamp: '' },
  snapshots: [
    {
      metadata: { key: 'turn', linger_duration_ms: 1000, transition_duration_ms: 500 },
      root: { kind: 'root', children: [structure(Crn, [part(1)]), { kind: 'camera', ref: 'cam', params: at(0) }] },
      animation: {
        kind: 'animation',
        params: { include_camera: true, frame_time_ms: 100 },
        children: [
          {
            kind: 'interpolate',
            params: {
              kind: 'vec3',
              target_ref: 'cam',
              property: 'position',
              start_ms: 0,
              duration_ms: 1000,
              start: at(0).position,
              end: at(100).position,
            },
          },
        ],
      },
    },
  ],
};

describe('a camera a document animates', () => {
  let p: StructPluginInternals;
  beforeEach(async () => {
    ({ p } = await cuedPlugin({ file: ['files.test'] }));
  });
  afterEach(() => p.dispose());

  it.each([
    ['more often than the frames come', 20],
    ['as often', 100],
    ['less often', 250],
  ])('moves as it says on a page that draws %s', async (_, every) => {
    const { host, canvas3d } = standInCanvasHost(undefined, { deferredReset: true });
    await p.attachCanvas(host);
    const r = await p.commands.run('data.load-mvs' as never, { data: JSON.stringify(story) } as never);
    expect(r).toMatchObject({ ok: true });
    await p.settle({ frames: false });
    let time = 0;
    const seen: number[] = [];
    for (let t = 0; t <= 1000; t += every) {
      p.host.engine.managers.snapshot.setSnapshotAnimationFrame(t, true);
      await p.settle({ frames: false });
      canvas3d.tick((time += every) as never);
      // (the position is moved along the view for the canvas's field of view)
      const [x, , z] = canvas3d.camera.state.position;
      seen.push((50 * x) / z - t / 10);
    }
    // a frame of the document's and one of the page's behind at most: it eases from the frame before
    const late = (Math.max(every, 100) + every) / 10;
    for (const x of seen) expect(Math.abs(x)).toBeLessThanOrEqual(late + 1e-3);
  });
});
