/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { createCopyRenderable } from '@molstar/graphics/gl/compute/util';
import type { WebGPUContext } from '@molstar/graphics/gl/contexts/webgpu';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

const Size = 4;

describe.skipIf(!WebGPU.module)('read-only depth passes on WebGPU', () => {
  it('bind the depth attachment as a texture, which a writable one can not', async () => {
    // a context of its own: its depth texture as its first frames leave it (`own`)
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 }, { own: true });
    try {
      await plugin.init();
      const graphics = plugin.canvas3d!.graphics as WebGPUContext;
      const { resources } = graphics;
      const color = resources.texture('image-uint8', 'rgba', 'ubyte', 'nearest');
      color.define(Size, Size);
      const depth = resources.texture('image-depth', 'depth-stencil', 'float-stencil', 'nearest');
      depth.define(Size, Size);
      const attachments = resources.renderPassAttachments([color], depth);
      // the depth in the red channel of the color target
      const copy = createCopyRenderable(graphics, depth);
      const pass = (depthReadOnly: boolean) => {
        graphics.beginRenderPass(attachments, { clear: { color: [0, 0, 0, 0] } });
        graphics.endRenderPass();
        graphics.beginRenderPass(attachments, { depthReadOnly });
        graphics.setViewport(0, 0, Size, Size);
        copy.render();
        graphics.endRenderPass();
      };
      // the first draw of a pipeline starts compiling it in the background (skipped), the second draws
      const draw = async (depthReadOnly: boolean) => {
        pass(depthReadOnly);
        await resources.pending.whenReady();
        pass(depthReadOnly);
        await graphics.waitForGpuCommandsComplete();
      };

      graphics.beginRenderPass(attachments, { clear: { depth: 0.25, stencil: 0 } });
      graphics.endRenderPass();
      await draw(true);
      const pixels = await graphics.readTextureData(color);
      expect(Math.abs(pixels.array[0] - 0.25 * 255)).toBeLessThanOrEqual(1);
      expect(graphics.takeErrors()).toEqual([]);

      // as an attachment that is written, the texture can not also be read in the pass
      await draw(false);
      expect(graphics.takeErrors().length).toBeGreaterThan(0);

      graphics.beginRenderPass(attachments, { depthReadOnly: true });
      expect(() => graphics.clear({ depth: 0 })).toThrow(/read-only/);
      graphics.endRenderPass();
    } finally {
      plugin.dispose();
    }
  });
});
