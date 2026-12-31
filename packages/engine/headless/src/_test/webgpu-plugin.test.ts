/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { getScratchBuffer, noteScratchTexture, ScratchIdleMs } from '@molstar/graphics/gl/compute/scratch';
import { stepClock } from './step-clock.js';
import { WebGPU } from './webgpu-module.js';
import { createWebGPUPlugin } from './webgpu-plugin.js';

describe.skipIf(!WebGPU.module)("plugins on the worker's WebGPU context", () => {
  it('begin without what an earlier one left idle: none of it let go while they count', async () => {
    const clock = stepClock();
    try {
      const before = await createWebGPUPlugin();
      await before.init();
      const { compute, resources } = before.canvas3d!.graphics;
      const texture = resources.texture('image-float32', 'rgba', 'float', 'nearest');
      // (its storage made as it is written)
      texture.load({ array: new Float32Array(64 * 64 * 4), width: 64, height: 64 });
      expect(resources.getByteCounts().texture).toBeGreaterThanOrEqual(64 * 64 * 16);
      noteScratchTexture(compute!, texture);
      getScratchBuffer(compute!, 'test-left-idle', 1 << 16);
      before.dispose();

      const plugin = await createWebGPUPlugin();
      try {
        await plugin.init();
        const held = () => {
          const { texture, storageBuffer } = resources.getByteCounts();
          return { texture, storageBuffer };
        };
        const made = held();
        await clock.pass(2 * ScratchIdleMs);
        expect(held()).toEqual(made);
      } finally {
        plugin.dispose();
        texture.destroy();
      }
    } finally {
      await clock.stop();
    }
  });
});
