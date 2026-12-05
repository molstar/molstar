/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { createWebGPUContext, requestWebGPUDevice } from '@molstar/graphics/gl/contexts/webgpu';
import { asWebGPUTexture } from '@molstar/graphics/gl/webgpu/texture';
import { WebGPU } from './webgpu-module.js';

// a render target's colour switched between 8-bit and half-float in place (the HDR colour chain): the same texture,
// its storage of the new format made by the next pass, the pass target described again
describe.skipIf(!WebGPU.module)("a render target's type on WebGPU", () => {
  it('switches between 8-bit and half-float in place, keeping light above 1 in half-float', async () => {
    const gpu = WebGPU.module!.create([]);
    const device = await requestWebGPUDevice('default', gpu);
    if (!device) throw new Error('no WebGPU device');
    const graphics = createWebGPUContext(device, { width: 16, height: 16 });
    try {
      const target = graphics.createRenderTarget(8, 4, 'depth-stencil', 'uint8', 'linear');
      const texture = asWebGPUTexture(target.texture);
      graphics.beginRenderPass(target, { clear: { color: [0.5, 0, 0, 1], depth: 1 } });
      graphics.flush();
      expect(texture.format).toBe('rgba8unorm');
      expect(target.getByteCount()).toBe(8 * 4 * 4 + target.depthRenderbuffer!.getByteCount());
      const version = texture.version;

      target.setType('fp16');
      expect(target.getType()).toBe('fp16');
      expect(target.texture).toBe(texture);
      expect(texture.format).toBe('rgba16float');
      expect(texture.getSource?.()).toMatchObject({ kind: 'image-float16', type: 'fp16' });
      // released until the next pass, a new view: holders of the old one see it is stale
      expect(texture.hasStorage).toBe(false);
      expect(texture.version).toBeGreaterThan(version);

      graphics.beginRenderPass(target, { clear: { color: [3, 0.25, 0, 1], depth: 1 } });
      graphics.flush();
      expect(target.getByteCount()).toBe(8 * 4 * 8 + target.depthRenderbuffer!.getByteCount());
      const data = (await graphics.readTextureData(texture)).array as Float32Array;
      expect(Array.from(data.subarray(0, 4))).toEqual([3, 0.25, 0, 1]);

      // and back: 8-bit, clamped again
      target.setType('uint8');
      expect(texture.format).toBe('rgba8unorm');
      graphics.beginRenderPass(target, { clear: { color: [3, 0.25, 0, 1], depth: 1 } });
      graphics.flush();
      const bytes = await graphics.readTextureAsync(texture, 0, 0, 1, 1);
      expect(Array.from(bytes)).toEqual([255, 64, 0, 255]);

      target.destroy();
      expect(graphics.takeErrors?.() ?? []).toEqual([]);
    } finally {
      graphics.destroy();
    }
  });

  it('keeps the type of the drawing buffer and of depth textures fixed', async () => {
    const gpu = WebGPU.module!.create([]);
    const device = await requestWebGPUDevice('default', gpu);
    if (!device) throw new Error('no WebGPU device');
    const graphics = createWebGPUContext(device, { width: 16, height: 16 });
    try {
      const drawTarget = graphics.createDrawTarget();
      expect(drawTarget.getType()).toBe('uint8');
      expect(() => drawTarget.setType('fp16')).toThrow();
      const depth = graphics.resources.texture('image-depth', 'depth', 'float', 'nearest');
      expect(() => depth.setType?.('fp16')).toThrow();
      depth.destroy();
    } finally {
      graphics.destroy();
    }
  });
});
