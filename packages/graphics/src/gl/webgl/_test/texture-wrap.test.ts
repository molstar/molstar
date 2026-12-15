/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { createTexture } from '../texture.js';

/** A WebGL2 context of no-ops and named constants, recording its `texParameteri` calls */
function createGl2() {
  class WebGL2RenderingContext {}
  vi.stubGlobal('WebGL2RenderingContext', WebGL2RenderingContext);
  const constants = new Map<string, number>();
  const parameters: [string, string][] = [];
  const name = (value: number) => [...constants].find(([, v]) => v === value)?.[0] ?? String(value);
  const gl = new Proxy(new WebGL2RenderingContext(), {
    get(target, key) {
      if (typeof key !== 'string') return undefined;
      if (/^[A-Z0-9_]+$/.test(key)) {
        if (!constants.has(key)) constants.set(key, constants.size + 1);
        return constants.get(key);
      }
      if (key === 'texParameteri') {
        return (_target: number, parameter: number, value: number) => parameters.push([name(parameter), name(value)]);
      }
      if (key === 'createTexture') return () => ({});
      return () => 0;
    },
  });
  return { gl: gl as WebGL2RenderingContext, parameters };
}

const noState = { currentRenderItemId: -1, boundTextures: [], restoreUnowned: () => {} };

describe('a WebGL2 texture', () => {
  it('clamps a 3d texture along all three axes, as WebGPU samples it: a read past the last layer is not the first', () => {
    const { gl, parameters } = createGl2();
    createTexture(gl as never, {} as never, 'volume-uint8', 'r', 'ubyte', 'linear', noState as never);
    const wraps = parameters.filter(([p]) => p.startsWith('TEXTURE_WRAP_'));
    expect(wraps).toEqual([
      ['TEXTURE_WRAP_S', 'CLAMP_TO_EDGE'],
      ['TEXTURE_WRAP_T', 'CLAMP_TO_EDGE'],
      ['TEXTURE_WRAP_R', 'CLAMP_TO_EDGE'],
    ]);
  });
});
