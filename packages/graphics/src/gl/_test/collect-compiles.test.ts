/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { getSphereRasterKernels } from '../compute/sphere-raster.js';
import { QuadSchema, QuadValues } from '../compute/util.js';
import type { GraphicsRenderVariant } from '../renderable/schema.js';
import { createSignatureProgramItem, type GlobalDefines, type ObjectSignature } from '../precompile.js';
import { acquireRuntimeProgram } from '../runtime-program.js';
import { createContext } from '../webgl/context.js';
import type { RenderItem } from '../webgl/render-item.js';
import { createWebGPUContext } from '../webgpu/context.js';
import { createGl } from './gl.shim.js';
import { createStubDevice } from './stub-gpu.js';

// `GraphicsResources.collectCompiles`: what a plan asks for as jobs, begun by whoever collects them, pending work only
// once a frame asks for it

const Globals: GlobalDefines = { dLightCount: 1, dColorMarker: true, dLinearColor: false, dEnvironment: 'off' };

const Plain: ObjectSignature = {
  type: 'mesh',
  merged: false,
  // (the clip objects' count: a loop's bound on WebGL1)
  defines: { dGeometryType: 'mesh', dColorType: 'uniform', dXrayShaded: 'off', dClipObjectCount: 0 },
  linearTextures: [],
  doubleSided: false,
  hasReflection: false,
  opaque: true,
  transparent: false,
  emissive: false,
};

const CompletionStatus = 0x91b1;

/** A context whose programs link in the background, each done as the test says so */
function createLinkingContext() {
  const gl = createGl(32, 32);
  const { getExtension, getProgramParameter } = gl;
  const linked: unknown[] = [];
  const done = new Set<unknown>();
  Object.assign(gl, {
    getExtension: (name: string) =>
      name === 'KHR_parallel_shader_compile' ? { COMPLETION_STATUS_KHR: CompletionStatus } : getExtension(name as any),
    getProgramParameter: (program: WebGLProgram, name: number) =>
      name === CompletionStatus ? done.has(program) : getProgramParameter(program, name),
    linkProgram: (program: WebGLProgram) => void linked.push(program),
  });
  return { ctx: createContext(gl), linked, finish: () => linked.forEach((p) => done.add(p)) };
}

describe('compiles collected on WebGL', () => {
  beforeEach(() => void vi.useFakeTimers());
  afterEach(() => void vi.useRealTimers());

  /** the programs of an object made, as a scene's commit does */
  function createItem(ctx: ReturnType<typeof createContext>) {
    const item = createSignatureProgramItem(ctx, Plain, 'blended', Globals)!;
    for (const variant of ['pick', 'marking'] as const) (item as RenderItem<GraphicsRenderVariant>).getProgram(variant);
    return item;
  }

  it('are linked as they are begun, once each, no frame waiting', async () => {
    const { ctx, linked, finish } = createLinkingContext();
    const { resources } = ctx;
    const collect = () => resources.collectCompiles(() => resources.linkPrograms(['pick']));
    createItem(ctx);
    const jobs = collect();
    expect(jobs.length).toBeGreaterThan(0);
    expect(linked).toEqual([]);
    expect(collect()).toEqual([]);

    const settled = vi.fn();
    void Promise.all(jobs.map((j) => j.start())).then(settled);
    expect(linked.length).toBe(jobs.length);
    expect(resources.pending.isReady()).toBe(true);
    await vi.advanceTimersByTimeAsync(100);
    expect(settled).not.toHaveBeenCalled();
    finish();
    await vi.advanceTimersByTimeAsync(100);
    expect(settled).toHaveBeenCalled();
    expect(collect()).toEqual([]);
    expect(resources.pending.trackedCount).toBe(0);
    ctx.destroy();
  });

  it('are pending work from a frame that asks for them on, begun or not', async () => {
    const { ctx, linked, finish } = createLinkingContext();
    const { resources } = ctx;
    createItem(ctx);
    const jobs = resources.collectCompiles(() => resources.linkPrograms(['pick', 'marking']));
    void jobs[0].start();
    expect(linked.length).toBe(1);
    resources.linkPrograms(['pick', 'marking']);
    expect(linked.length).toBe(jobs.length);
    expect(resources.pending.isReady()).toBe(false);
    // begun by the frame
    for (const job of jobs) void job.start();
    expect(linked.length).toBe(jobs.length);
    finish();
    await vi.advanceTimersByTimeAsync(100);
    expect(resources.pending.isReady()).toBe(true);
    ctx.destroy();
  });

  it('are asked for anew once dropped', () => {
    const { ctx, linked } = createLinkingContext();
    const { resources } = ctx;
    const collect = () => resources.collectCompiles(() => resources.linkPrograms(['pick']));
    createItem(ctx);
    const jobs = collect();
    for (const job of jobs) job.drop();
    for (const job of jobs) void job.start();
    expect(linked).toEqual([]);
    expect(collect().length).toBe(jobs.length);
    ctx.destroy();
  });

  it('of programs a plan makes: no frame links or waits for them until one draws with them', () => {
    const { ctx, linked } = createLinkingContext();
    const { resources } = ctx;
    const jobs = resources.collectCompiles(() => {
      const item = createItem(ctx);
      resources.preparePipelines([{ item, variant: 'pick', state: {}, target: undefined as any }]);
    });
    expect(jobs.length).toBe(1);
    resources.linkPrograms();
    expect(resources.finalizePrograms()).toBe(true);
    expect(linked).toEqual([]);

    // an object of the scene's
    createItem(ctx);
    resources.linkPrograms(['pick']);
    expect(linked.length).toBe(1);
    expect(resources.finalizePrograms(['pick'])).toBe(false);
    ctx.destroy();
  });

  /** an effect that draws nothing until its program is ready (a background of a shader), planned */
  function planRuntimeProgram(ctx: ReturnType<typeof createContext>, glsl: string) {
    const program = acquireRuntimeProgram('test-collect', { glsl });
    const getState = () => ctx.getProgramStatus(program.shaderCode).state;
    const states: string[] = [];
    const jobs = ctx.resources.collectCompiles(() => {
      ctx.createComputeRenderItem('triangles', program.shaderCode, QuadSchema, { ...QuadValues });
      states.push(getState());
    });
    return { jobs, states, getState, release: program.release };
  }
  const Red = 'void main() {\n    gl_FragColor = vec4(1.0, 0.0, 0.0, 1.0);\n}';

  it('of a program whose status alone is asked for: a job, and a frame that asks too waits for it', async () => {
    for (const isBegun of [true, false]) {
      const { ctx, linked, finish } = createLinkingContext();
      const { pending } = ctx.resources;
      const { jobs, states, getState, release } = planRuntimeProgram(ctx, Red);
      expect([states, jobs.length, linked.length]).toEqual([['compiling'], 1, 0]);
      if (isBegun) void jobs[0].start();
      expect(pending.isReady()).toBe(true);
      expect(getState()).toBe('compiling');
      expect(linked.length).toBe(1);
      expect(pending.isReady()).toBe(false);
      finish();
      await vi.advanceTimersByTimeAsync(100);
      expect(pending.isReady()).toBe(true);
      expect(getState()).toBe('ready');
      release();
      ctx.destroy();
    }
  });

  it('of a program that cannot be linked: its status, no throw', async () => {
    for (const isBegun of [true, false]) {
      const { ctx } = createLinkingContext();
      const { jobs, getState, release } = planRuntimeProgram(ctx, `#bogus\n${Red}`);
      const settled = vi.fn();
      if (isBegun) await jobs[0].start().then(settled);
      expect(settled).toHaveBeenCalledTimes(isBegun ? 1 : 0);
      expect(getState()).toBe('error');
      release();
      ctx.destroy();
    }
  });

  it('are done with where the context is lost meanwhile', async () => {
    const { ctx } = createLinkingContext();
    createItem(ctx);
    const [job] = ctx.resources.collectCompiles(() => ctx.resources.linkPrograms(['pick']));
    const settled = vi.fn();
    void job.start().then(settled);
    ctx.setContextLost();
    ctx.destroy({ lost: true });
    await vi.advanceTimersByTimeAsync(100);
    expect(settled).toHaveBeenCalled();
    expect(vi.getTimerCount()).toBe(0);
  });

  it('are asked for anew where the plan throws', () => {
    const { ctx } = createLinkingContext();
    const { resources } = ctx;
    createItem(ctx);
    const collect = (then: () => void) =>
      resources.collectCompiles(() => {
        resources.linkPrograms(['pick']);
        then();
      });
    const fail = () => {
      throw new Error('test');
    };
    expect(() => collect(fail)).toThrow('test');
    expect(resources.isCollecting).toBe(false);
    expect(collect(() => {}).length).toBeGreaterThan(0);
    ctx.destroy();
  });
});

describe('compiles collected on WebGPU', () => {
  it('kernels: begun as jobs, or by a frame that asks for them', async () => {
    const ctx = createWebGPUContext(createStubDevice(), { width: 32, height: 32 });
    const { resources, compute } = ctx;
    // the context's own
    const own = resources.pending.trackedCount;
    const [front, back] = [getSphereRasterKernels(false, false), getSphereRasterKernels(true, false)];
    const collect = () =>
      resources.collectCompiles(() => {
        void compute.prepareKernels(front);
        void compute.prepareKernels(back);
      });
    const jobs = collect();
    expect(jobs.length).toBeGreaterThan(front.length);
    expect(collect()).toEqual([]);
    expect(resources.pending.trackedCount).toBe(own);
    expect(compute.hasKernels(front)).toBe(false);

    const wait = compute.prepareKernels(front);
    expect(resources.pending.trackedCount).toBe(own + front.length);
    await wait;
    expect(compute.hasKernels(front)).toBe(true);
    expect(compute.hasKernels(back)).toBe(false);

    await Promise.all(jobs.map((j) => j.start()));
    expect(compute.hasKernels(back)).toBe(true);
    expect(resources.pending.trackedCount).toBe(own + front.length);
    expect(collect()).toEqual([]);
    ctx.destroy();
  });

  it('a runtime program: its module pending work once a frame asks for its status', async () => {
    const ctx = createWebGPUContext(createStubDevice(), { width: 32, height: 32 });
    const { pending } = ctx.resources;
    const own = pending.trackedCount;
    const wgsl =
      '@fragment\nfn fragmentMain(in: VertexOutput) -> @location(0) vec4<f32> {\n    return vec4<f32>(1.0);\n}';
    const program = acquireRuntimeProgram('test-collect', { wgsl });
    const getState = () => ctx.getProgramStatus(program.shaderCode).state;
    ctx.resources.collectCompiles(() => {
      ctx.createComputeRenderItem('triangles', program.shaderCode, QuadSchema, { ...QuadValues });
      ctx.resources.linkPrograms(['compute']);
      expect(getState()).toBe('compiling');
    });
    expect(pending.trackedCount).toBe(own);
    expect(getState()).toBe('compiling');
    expect(getState()).toBe('compiling');
    expect(pending.trackedCount).toBe(own + 1);
    await pending.whenReady();
    expect(getState()).toBe('ready');
    program.release();
    ctx.destroy();
  });
});
