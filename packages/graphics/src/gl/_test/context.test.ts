/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import type { GraphicsContext } from '../context.js';
import type { GlobalBindings } from '../render-item.js';
import { GlobalUniformSchema } from '../renderable/schema.js';
import { ShaderCode } from '../shader-code.js';
import { createNullTexture, type Texture } from '../texture.js';
import { isWebGLContext } from '../webgl/context.js';
import { asWebGLGlobalBindings, isWebGLGlobalBindings } from '../webgl/global-bindings.js';
import { asGLTexture, isGLTexture } from '../webgl/texture.js';
import { tryGetGLContext } from './gl.js';

/** stand-ins for objects of another backend */
const foreignTexture = { id: -1 } as Texture;
const foreignGlobals: GlobalBindings = {
  textures: [],
  invalidate: () => {},
  setSolidInteriorCap: () => {},
  destroy: () => {},
};

/** whether the optional `gl` package can create a context (`pnpm native:install`) */
const hasGl = (() => {
  const ctx = tryGetGLContext(1, 1);
  ctx?.destroy();
  return !!ctx;
})();

describe('graphics context', () => {
  it('isWebGLContext rejects other contexts', () => {
    expect(isWebGLContext({} as GraphicsContext)).toBe(false);
  });

  it.skipIf(!hasGl)('isWebGLContext accepts WebGL contexts', { tags: ['medium'] }, () => {
    const ctx = tryGetGLContext(32, 32)!;
    expect(isWebGLContext(ctx)).toBe(true);
    ctx.destroy();
  });

  it.skipIf(!hasGl)('supports the programs whose GLSL is registered only', { tags: ['medium'] }, () => {
    const ctx = tryGetGLContext(1, 1)!;
    // a built-in program; one of WGSL only (an outside effect without GLSL) not drawn
    expect(ctx.isProgramSupported(ShaderCode('mesh'))).toBe(true);
    expect(ctx.isProgramSupported(ShaderCode('a-program-of-wgsl-only'))).toBe(false);
    ctx.destroy();
  });

  it.skipIf(!hasGl)(
    'puts back the state a host changed that Mol* never sets, at the next pass',
    {
      tags: ['medium'],
    },
    () => {
      const ctx = tryGetGLContext(4, 4)!;
      const gl = (ctx as unknown as { gl: WebGLRenderingContext | WebGL2RenderingContext }).gl;
      const webgl2 = typeof WebGL2RenderingContext !== 'undefined' && gl instanceof WebGL2RenderingContext;
      // a host's calls between frames
      gl.enable(gl.POLYGON_OFFSET_FILL);
      gl.enable(gl.SAMPLE_COVERAGE);
      gl.enable(gl.SAMPLE_ALPHA_TO_COVERAGE);
      gl.disable(gl.DITHER);
      gl.depthRange(0.25, 0.75);
      gl.pixelStorei(gl.PACK_ALIGNMENT, 8);
      if (webgl2) {
        const gl2 = gl as WebGL2RenderingContext;
        gl2.enable(gl2.RASTERIZER_DISCARD);
        gl2.pixelStorei(gl2.UNPACK_ROW_LENGTH, 7);
        gl2.pixelStorei(gl2.PACK_SKIP_ROWS, 2);
        gl2.bindBuffer(gl2.PIXEL_UNPACK_BUFFER, gl2.createBuffer());
        gl2.bindSampler(0, gl2.createSampler());
      }
      ctx.invalidateState();
      ctx.beginRenderPass('drawing-buffer');
      expect(gl.isEnabled(gl.POLYGON_OFFSET_FILL)).toBe(false);
      expect(gl.isEnabled(gl.SAMPLE_COVERAGE)).toBe(false);
      expect(gl.isEnabled(gl.SAMPLE_ALPHA_TO_COVERAGE)).toBe(false);
      expect(gl.isEnabled(gl.DITHER)).toBe(true);
      expect(Array.from(gl.getParameter(gl.DEPTH_RANGE) as Float32Array)).toEqual([0, 1]);
      expect(gl.getParameter(gl.PACK_ALIGNMENT)).toBe(4);
      if (webgl2) {
        const gl2 = gl as WebGL2RenderingContext;
        expect(gl2.isEnabled(gl2.RASTERIZER_DISCARD)).toBe(false);
        expect(gl2.getParameter(gl2.UNPACK_ROW_LENGTH)).toBe(0);
        expect(gl2.getParameter(gl2.PACK_SKIP_ROWS)).toBe(0);
        expect(gl2.getParameter(gl2.PIXEL_UNPACK_BUFFER_BINDING)).toBeNull();
        gl2.activeTexture(gl2.TEXTURE0);
        expect(gl2.getParameter(gl2.SAMPLER_BINDING)).toBeNull();
      }
      ctx.destroy();
    },
  );

  it('isGLTexture rejects textures not of the WebGL resources', () => {
    expect(isGLTexture(foreignTexture)).toBe(false);
    expect(isGLTexture(createNullTexture())).toBe(false);
    expect(() => asGLTexture(foreignTexture)).toThrow(/another backend/);
  });

  it.skipIf(!hasGl)('isGLTexture accepts textures of the WebGL resources', { tags: ['medium'] }, () => {
    const ctx = tryGetGLContext(32, 32)!;
    const texture = ctx.resources.texture('image-uint8', 'rgba', 'ubyte', 'nearest');
    expect(isGLTexture(texture)).toBe(true);
    expect(asGLTexture(texture)).toBe(texture);
    ctx.destroy();
  });

  it('isWebGLGlobalBindings rejects global bindings of other contexts', () => {
    expect(isWebGLGlobalBindings(foreignGlobals)).toBe(false);
    expect(() => asWebGLGlobalBindings(foreignGlobals)).toThrow(/another backend/);
  });

  it.skipIf(!hasGl)('isWebGLGlobalBindings accepts global bindings of the WebGL context', { tags: ['medium'] }, () => {
    const ctx = tryGetGLContext(32, 32)!;
    const globals = ctx.createGlobalBindings(GlobalUniformSchema, [], []);
    expect(isWebGLGlobalBindings(globals)).toBe(true);
    globals.destroy();
    ctx.destroy();
  });
});
