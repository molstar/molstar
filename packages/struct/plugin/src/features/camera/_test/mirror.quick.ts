/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A still frame costs the plugin nothing (plugin › Canvas › Performance): the canvas draws (TAA, illumination) with the
// camera unmoved, and every plugin listener of the frame (the bridge, the camera's mirror, settle's notice) allocates
// 0 B. A moved camera writes one state. By hand, never in CI:
// `npx vitest run -c packages/struct/plugin/vitest.perf.config.ts`.

import { measureBytesPerStep, QUIET } from '@molstar/test-harness/alloc';
import type { BehaviorSubject } from '@molstar/core/reactive';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { testStructPlugin } from '../../../testing.js';
import type { StructPlugin } from '../../../plugin.js';
import { standInCanvasHost } from '../../canvas/_test/stand-in.js';

let plugin: StructPlugin;
let standIn: ReturnType<typeof standInCanvasHost>;
beforeAll(async () => {
  plugin = await testStructPlugin();
  standIn = standInCanvasHost();
  await plugin.attachCanvas(standIn.host);
  await plugin.settle({ frames: false });
});
afterAll(() => plugin.dispose());

describe('the camera mirror', () => {
  it('a still frame allocates nothing', () => {
    const didDraw = standIn.canvas3d.didDraw as unknown as BehaviorSubject<number>;
    const r = measureBytesPerStep((i) => didDraw.next(i));
    expect(r.bytesPerStep).toBeLessThan(QUIET);
  });

  it('a moved camera writes the model once a frame', () => {
    const camera = standIn.canvas3d.camera;
    const didDraw = standIn.canvas3d.didDraw as unknown as BehaviorSubject<number>;
    const before = plugin.models.camera.view().value;
    camera.state.target[0] += 1;
    didDraw.next(-1);
    expect(plugin.models.camera.view().value).not.toBe(before);
    expect(plugin.models.camera.view().value.target[0]).toBe(camera.state.target[0]);
  });
});
