/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { QuadSchema, QuadValues } from '@molstar/graphics/gl/compute/util';
import { acquireRuntimeProgram } from '@molstar/graphics/gl/runtime-program';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { WebGPU } from './webgpu-module.js';

const good = [
  '@fragment',
  'fn fragmentMain(in: VertexOutput) -> @location(0) vec4<f32> {',
  '    return vec4<f32>(in.position.xy * uObject.uQuadScale, 0.0, 1.0);',
  '}',
].join('\n');
// line 4: an unresolved name, after a conditional (its lines kept)
const bad = [
  '#ifdef dNothing',
  '#endif',
  'fn fragmentMain(in: VertexOutput) -> @location(0) vec4<f32> {',
  '    return vec4<f32>(missing);',
  '}',
].join('\n');

// a user's WGSL compiled by Dawn: its errors in its own lines, through the declarations and the quad stage before it
describe.skipIf(!WebGPU.module)('a runtime program on WebGPU (Dawn)', () => {
  it('is ready, or fails with its errors in the lines of its fragment source', async () => {
    const plugin = await HeadlessPluginContext.create(
      { webgpu: WebGPU.module! },
      DefaultPluginSpec(),
      { width: 16, height: 16 },
      { backend: 'webgpu' },
    );
    const ok = acquireRuntimeProgram('test-dawn', { wgsl: good });
    const failing = acquireRuntimeProgram('test-dawn', { wgsl: `@fragment\n${bad}` });
    try {
      await plugin.init();
      const graphics = plugin.canvas3d!.graphics;
      const items = [ok, failing].map((p) =>
        graphics.createComputeRenderItem('triangles', p.shaderCode, QuadSchema, { ...QuadValues }),
      );
      graphics.resources.linkPrograms(['compute']);
      await graphics.resources.pending.whenReady();
      // the compilation info arrives on its own
      for (let i = 0; i < 50 && graphics.getProgramStatus(failing.shaderCode).state === 'compiling'; ++i) {
        await new Promise((resolve) => setTimeout(resolve, 10));
      }
      expect(graphics.getProgramStatus(ok.shaderCode)).toEqual({ state: 'ready' });
      const status = graphics.getProgramStatus(failing.shaderCode);
      expect(status.state).toBe('error');
      if (status.state === 'error') {
        expect(status.errors.some((e) => e.line === 5 && /missing/.test(e.message))).toBe(true);
      }
      for (const item of items) item.destroy();
    } finally {
      ok.release();
      failing.release();
      plugin.dispose();
    }
  });
});
