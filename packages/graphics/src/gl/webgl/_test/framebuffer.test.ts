/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it, vi } from 'vitest';
import type { GLRenderingContext } from '../compat.js';
import { createOutsideFramebuffer } from '../framebuffer.js';

class Renderbuffer {}
class Texture {}

/** a context recording the depth attachment, its `isRenderbuffer` throwing on a texture as a browser's does */
function context() {
  const attached: string[] = [];
  const gl = {
    FRAMEBUFFER: 1,
    FRAMEBUFFER_COMPLETE: 2,
    COLOR_ATTACHMENT0: 3,
    DEPTH_ATTACHMENT: 4,
    DEPTH_STENCIL_ATTACHMENT: 5,
    TEXTURE_2D: 6,
    RENDERBUFFER: 7,
    createFramebuffer: () => ({}),
    bindFramebuffer() {},
    checkFramebufferStatus: () => 2,
    isRenderbuffer(o: unknown) {
      if (!(o instanceof Renderbuffer)) throw new TypeError('not a WebGLRenderbuffer');
      return true;
    },
    framebufferTexture2D: (_: number, attachment: number) => attached.push(`texture ${attachment}`),
    framebufferRenderbuffer: (_: number, attachment: number) => attached.push(`renderbuffer ${attachment}`),
  };
  return { gl: gl as unknown as GLRenderingContext, attached };
}

describe('createOutsideFramebuffer', () => {
  it("attaches the caller's depth texture or renderbuffer, told apart by its class in a browser", () => {
    vi.stubGlobal('WebGLRenderbuffer', Renderbuffer);
    for (const [depth, kind] of [
      [new Texture(), 'texture'],
      [new Renderbuffer(), 'renderbuffer'],
    ] as const) {
      const { gl, attached } = context();
      const fb = createOutsideFramebuffer(gl, { color: new Texture() as WebGLTexture, depth: depth as WebGLTexture });
      fb.bind();
      expect(attached).toEqual(['texture 3', `${kind} 4`]);
    }
  });
});
