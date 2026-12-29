/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { createGpuCulling, type GpuCullingHost } from '../renderer/gpu-culling.js';
import type { Scene } from '../scene.js';

/** a renderable culled on the GPU in two phases, its culls counted */
function createCulled(visible: boolean) {
  const calls = { first: 0, second: 0 };
  return {
    calls,
    state: { visible },
    recordsVersion: 1,
    prepareCull: () => ++calls.first > 0,
    needsCullSecond: () => true,
    prepareCullSecond: () => ++calls.second > 0,
  };
}

describe('gpu culling', () => {
  it('leaves hidden objects out of both phases, culled again once shown', () => {
    const shown = createCulled(true);
    const hidden = createCulled(false);
    const scene = { renderables: [shown, hidden] } as unknown as Scene.Group;
    const props = { sphereRaster: 'off', sphereRasterRadius: 1, sphereRasterObjects: 1 };
    // what it reads of the renderer without a raster
    const culling = createGpuCulling({ props, ctx: { flush() {} }, frame: {} } as unknown as GpuCullingHost);

    culling.prepare(scene, true);
    expect(culling.culledCount).toBe(1);
    expect(culling.secondPending).toBe(1);
    expect(culling.records).toBe(1);
    culling.prepareSecond(scene, undefined);
    expect(shown.calls).toEqual({ first: 1, second: 1 });
    expect(hidden.calls).toEqual({ first: 0, second: 0 });

    hidden.state.visible = true;
    culling.prepare(scene, true);
    culling.prepareSecond(scene, undefined);
    expect(culling.culledCount).toBe(2);
    expect(hidden.calls).toEqual({ first: 1, second: 1 });
  });
});
