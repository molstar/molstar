/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { QuadSchema, QuadValues } from '../compute/util.js';
import { acquireRuntimeProgram } from '../runtime-program.js';
import { createWebGPUContext } from '../webgpu/context.js';
import { createStubDevice } from './stub-gpu.js';

/** the marker of the line the stub compiler reports an error at */
const Bad = 'let x: f32 = missing;';
const good = '@fragment\nfn fragmentMain(in: VertexOutput) -> @location(0) vec4<f32> {\n    return vec4<f32>(1.0);\n}';
const bad = `@fragment\nfn fragmentMain(in: VertexOutput) -> @location(0) vec4<f32> {\n    ${Bad}\n    return vec4<f32>(x);\n}`;

/** a stub device whose compiler reports an error at the line holding `Bad`, its column that of `missing` */
function createDevice(): GPUDevice {
  const device = createStubDevice();
  const createShaderModule = (descriptor: GPUShaderModuleDescriptor) => {
    const lines = descriptor.code.split('\n');
    const index = lines.findIndex((l) => l.includes(Bad));
    const messages =
      index < 0
        ? []
        : [
            {
              type: 'error',
              message: "unresolved value 'missing'",
              lineNum: index + 1,
              linePos: lines[index].indexOf('missing') + 1,
            },
          ];
    const module = device.createShaderModule(descriptor);
    return new Proxy(module, {
      get: (target, key) =>
        key === 'getCompilationInfo' ? () => Promise.resolve({ messages }) : target[key as keyof typeof target],
    });
  };
  return new Proxy(device, {
    get: (target, key) => (key === 'createShaderModule' ? createShaderModule : target[key as keyof GPUDevice]),
  });
}

const settled = () => new Promise((resolve) => setTimeout(resolve, 0));

describe('a runtime program on WebGPU', () => {
  it('compiles, then is ready or fails with its errors in the lines of its fragment source', async () => {
    const ctx = createWebGPUContext(createDevice(), { width: 16, height: 16 });
    const ok = acquireRuntimeProgram('test-webgpu', { wgsl: good });
    const failing = acquireRuntimeProgram('test-webgpu', { wgsl: bad });
    expect(ctx.getProgramStatus(ok.shaderCode).state).toBe('unused');

    const items = [ok, failing].map((p) =>
      ctx.createComputeRenderItem('triangles', p.shaderCode, QuadSchema, { ...QuadValues }),
    );
    // made ahead of the first draw (else by it)
    ctx.resources.linkPrograms(['compute']);
    expect(ctx.getProgramStatus(ok.shaderCode).state).toBe('compiling');
    await settled();
    expect(ctx.getProgramStatus(ok.shaderCode)).toEqual({ state: 'ready' });
    expect(ctx.getProgramStatus(failing.shaderCode)).toEqual({
      state: 'error',
      errors: [{ message: "unresolved value 'missing'", line: 3, column: 18 }],
    });

    // released, its programs are dropped from the context
    const programs = ctx.stats.resourceCounts.program;
    for (const item of items) item.destroy();
    failing.release();
    expect(ctx.stats.resourceCounts.program).toBeLessThan(programs);
    expect(ctx.getProgramStatus(failing.shaderCode).state).toBe('unused');
    ok.release();
    ctx.destroy();
  });

  it("reads no directive in its source's comments, as on WebGL", async () => {
    const ctx = createWebGPUContext(createDevice(), { width: 16, height: 16 });
    const commented = acquireRuntimeProgram('test-webgpu', {
      wgsl: ['/* a comment of lines,', '#bogus', '#if dNothing', '*/', good].join('\n'),
    });
    const item = ctx.createComputeRenderItem('triangles', commented.shaderCode, QuadSchema, { ...QuadValues });
    ctx.resources.linkPrograms(['compute']);
    await settled();
    expect(ctx.getProgramStatus(commented.shaderCode)).toEqual({ state: 'ready' });
    item.destroy();
    commented.release();
    ctx.destroy();
  });

  it('compiles its module in an error scope: an invalid source is its status, not an uncaptured device error', () => {
    const calls: string[] = [];
    const inner = createDevice();
    const device = new Proxy(inner, {
      get: (target, key) => {
        const value = target[key as keyof GPUDevice];
        if (key !== 'pushErrorScope' && key !== 'popErrorScope' && key !== 'createShaderModule') return value;
        return (...args: unknown[]) => {
          calls.push(key);
          return (value as (...a: unknown[]) => unknown).apply(target, args);
        };
      },
    });
    const ctx = createWebGPUContext(device, { width: 16, height: 16 });
    const failing = acquireRuntimeProgram('test-webgpu', { wgsl: bad });
    calls.length = 0;
    const item = ctx.createComputeRenderItem('triangles', failing.shaderCode, QuadSchema, { ...QuadValues });
    ctx.resources.linkPrograms(['compute']);
    const at = calls.indexOf('createShaderModule');
    expect(calls.slice(at - 1, at + 2)).toEqual(['pushErrorScope', 'createShaderModule', 'popErrorScope']);
    item.destroy();
    failing.release();
    ctx.destroy();
  });
});
