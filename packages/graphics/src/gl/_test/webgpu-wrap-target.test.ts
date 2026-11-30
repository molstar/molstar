/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { TextureUsage } from '../webgpu/constants.js';
import { createWebGPUContext } from '../webgpu/context.js';
import { createStubDevice } from './stub-gpu.js';

describe('wrapTarget on WebGPU', () => {
  const device = createStubDevice();
  const ctx = createWebGPUContext(device, { width: 16, height: 16 });
  const texture = (format: GPUTextureFormat, desc: Partial<GPUTextureDescriptor> = {}) =>
    device.createTexture({ size: [16, 16], format, usage: TextureUsage.RENDER_ATTACHMENT, ...desc });

  it('wraps a single-sampled color texture with a depth texture of its size', () => {
    const target = ctx.wrapTarget({ color: texture('rgba8unorm'), depth: texture('depth24plus') });
    expect([target.getWidth(), target.getHeight()]).toEqual([16, 16]);
    target.destroy();
  });

  it('throws for textures a pass cannot draw into as wrapped', () => {
    for (const color of [
      texture('rgba8unorm', { sampleCount: 4 }),
      texture('rgba8unorm', { mipLevelCount: 2 }),
      texture('rgba8unorm', { size: [16, 16, 2] }),
    ]) {
      expect(() => ctx.wrapTarget({ color })).toThrow(/single-sampled/);
    }
    expect(() =>
      ctx.wrapTarget({ color: texture('rgba8unorm'), depth: texture('depth24plus', { size: [8, 8] }) }),
    ).toThrow(/size/);
  });
});
