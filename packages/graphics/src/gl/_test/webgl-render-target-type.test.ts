/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it, vi } from 'vitest';
import { asGLTexture } from '../webgl/texture.js';
import { tryGetGLContext } from './gl.js';

// a render target's colour switched in place on WebGL (the HDR colour chain): the same GL texture re-specified of the
// new type, its framebuffer attachment kept; the half-float storage checked by its specification, a draw by a round trip
// back to 8-bit; on a context without half-float targets (the native backend, headless-gl: WebGL1) the switch is
// refused with the texture as it was
describe("a render target's type on WebGL", () => {
  const ctx = tryGetGLContext(16, 16);

  (ctx ? it : it.skip)(
    'specifies the same texture again of the new type, drawn into after a round trip',
    { tags: ['medium'] },
    async () => {
      const graphics = ctx!;
      const { gl } = graphics;
      const target = graphics.createRenderTarget(8, 4, 'none', 'uint8', 'nearest');
      const texture = asGLTexture(target.texture);
      const object = texture.getGLTexture();
      graphics.beginRenderPass(target, { clear: { color: [1, 0, 0, 1] } });
      expect(Array.from(await graphics.readRenderTarget(target, 0, 0, 1, 1))).toEqual([255, 0, 0, 255]);
      expect(texture.type).toBe(gl.UNSIGNED_BYTE);

      if (!graphics.capabilities.halfFloatTexture) {
        // a context without half-float textures (headless-gl): refused, the texture as it was
        expect(() => target.setType('fp16')).toThrow();
        expect(target.getType()).toBe('uint8');
        expect(texture.type).toBe(gl.UNSIGNED_BYTE);
        expect(texture.getSource?.()).toMatchObject({ kind: 'image-uint8', type: 'ubyte' });
      } else {
        const specify = vi.spyOn(gl, 'texImage2D');
        target.setType('fp16');
        expect(target.getType()).toBe('fp16');
        expect(texture.getGLTexture()).toBe(object);
        expect(texture.type).not.toBe(gl.UNSIGNED_BYTE);
        expect(texture.getSource?.()).toMatchObject({ kind: 'image-float16', type: 'fp16' });
        // released to 1×1 of the new type until the next pass
        expect(specify).toHaveBeenLastCalledWith(
          gl.TEXTURE_2D,
          0,
          texture.internalFormat,
          1,
          1,
          0,
          texture.format,
          texture.type,
          null,
        );
        vi.restoreAllMocks();
      }

      target.setType('uint8');
      expect(texture.type).toBe(gl.UNSIGNED_BYTE);
      graphics.beginRenderPass(target, { clear: { color: [0, 1, 0, 1] } });
      expect(Array.from(await graphics.readRenderTarget(target, 0, 0, 1, 1))).toEqual([0, 255, 0, 255]);
      expect(texture.getGLTexture()).toBe(object);
      target.destroy();
    },
  );

  (ctx ? it : it.skip)('keeps the type of depth textures fixed', { tags: ['medium'] }, () => {
    const texture = ctx!.resources.texture('image-uint8', 'rgba', 'ubyte', 'nearest');
    expect(() => texture.setType?.('ubyte')).not.toThrow();
    if (ctx!.capabilities.depthTexture) {
      const depth = ctx!.resources.texture('image-depth', 'depth', 'ushort', 'nearest');
      expect(() => depth.setType?.('fp16')).toThrow();
      depth.destroy();
    }
    texture.destroy();
  });
});
