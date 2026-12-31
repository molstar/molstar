/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { createWebGPUContext, requestWebGPUDevice, type WebGPUContext } from '@molstar/graphics/gl/contexts/webgpu';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { defaultImagePassParams, type HeadlessScreenshotHelperOptions } from '@molstar/engine-headless/screenshot';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import type { PluginSpec } from '@molstar/engine/spec';
import { ImageWaitTimes } from '@molstar/graphics/canvas3d/passes/image';
import { releaseIdleVertexArenas } from '@molstar/graphics/gl/compute/marching-cubes/arena';
import { releaseScratchBuffers } from '@molstar/graphics/gl/compute/scratch';
import type { PendingWork } from '@molstar/graphics/gl/pending-work';
import { WebGPU } from './webgpu-module.js';

/**
 * How long an image, and `Canvas3D.whenLevelsMade`, of a file with a plugin here wait for the levels a view wants (ms):
 * past the default they go on with coarser ones, on a software renderer (CI's) another picture. The default again after
 * the file (`vitest.setup.ts`)
 */
const LevelsMs = 120_000;
const { levelsMs: defaultLevelsMs } = ImageWaitTimes;
const TestResets = Symbol.for('molstar.test.resets');
(globalThis as Record<symbol, Set<() => void> | undefined>)[TestResets]?.add(() => {
  ImageWaitTimes.levelsMs = defaultLevelsMs;
});

/**
 * `graphics`' pending work settled within `ms`, else an error naming `what` and the work tracked last (a wait that
 * would only time out the test, e.g. on a software Vulkan, says what it waited for)
 */
export async function whenReadyWithin(
  graphics: { readonly resources: { readonly pending: PendingWork } },
  what: string,
  ms = 20_000,
) {
  const { pending } = graphics.resources;
  let timer: ReturnType<typeof setTimeout> | undefined;
  const timeout = new Promise<never>((_, reject) => {
    timer = setTimeout(() => {
      const recent = pending.trackedSince(pending.trackedCount - 16).join(', ');
      reject(new Error(`${what}: pending work not settled within ${ms} ms; tracked last: ${recent}`));
    }, ms);
  });
  try {
    await Promise.race([pending.whenReady(), timeout]);
  } finally {
    clearTimeout(timer);
  }
}

/**
 * One WebGPU context a worker for the tests' plugins (`createWebGPUPlugin`): the files of a worker share its module
 * registry (`isolate: false`), so its device is requested once and a pipeline compiled once, not again by every file
 * (a device about 0.35 s, the first frames' pipelines most of a test). Made again where a test lost it
 */
let shared: Promise<WebGPUContext> | undefined;

async function getSharedContext() {
  const current = shared && (await shared);
  if (current && !current.isContextLost) return current;
  shared = (async () => {
    const gpu = WebGPU.module!.create([]);
    const device = await requestWebGPUDevice('default', gpu);
    if (!device) throw new Error('no WebGPU adapter available');
    return createWebGPUContext(device, {
      width: 64,
      height: 64,
      // also keeps `gpu` alive with the context (collecting it while its device is in use crashes Dawn's bindings)
      requestDevice: () => requestWebGPUDevice('default', gpu),
      ownsDevice: true,
    });
  })();
  return shared;
}

export interface WebGPUPluginOptions extends Omit<HeadlessScreenshotHelperOptions, 'backend' | 'graphics'> {
  /**
   * a context of its own, not the worker's: a test that loses, replaces or releases its device, that reads what a new
   * context compiles, or whose context takes options (`webgpu`, which give one of its own as well)
   */
  readonly own?: boolean;
  /**
   * images of 16 samples, as the image pass' default: for a test of what they do (the scene is drawn once each, most of a
   * test's time on a software renderer). One without, as `imagePass` says where given
   */
  readonly multiSample?: boolean;
}

/**
 * A headless plugin on WebGPU, its canvas drawing with the worker's context (`getSharedContext`) unless `own`: its
 * disposal leaves the context. One plugin on the shared context at a time (one drawing buffer, sized to the plugin's)
 */
export async function createWebGPUPlugin(
  spec: PluginSpec = DefaultPluginSpec(),
  size: { width: number; height: number } = { width: 64, height: 64 },
  options: WebGPUPluginOptions = {},
) {
  const { own, multiSample, ...rest } = options;
  ImageWaitTimes.levelsMs = LevelsMs;
  const imagePass = defaultImagePassParams();
  if (!multiSample) imagePass.multiSample = { ...imagePass.multiSample!, mode: 'off' };
  const graphics = own || rest.webgpu ? undefined : await getSharedContext();
  if (graphics) {
    if (live) {
      throw new Error(
        'a plugin on the shared WebGPU context is not disposed yet: one at a time (its drawing buffer), else `own`',
      );
    }
    // what an earlier plugin left: its work done, its errors not this one's, what it left idle released now and not
    // seconds later, in the middle of what this one's test counts
    await whenReadyWithin(graphics, "an earlier plugin's work on the shared context");
    if (graphics.compute) {
      releaseScratchBuffers(graphics.compute);
      releaseIdleVertexArenas(graphics.compute);
    }
    graphics.takeErrors();
  }
  const plugin = await HeadlessPluginContext.create({ webgpu: WebGPU.module! }, spec, size, {
    ...rest,
    imagePass: { ...imagePass, ...rest.imagePass },
    backend: 'webgpu',
    ...(graphics ? { graphics } : {}),
  });
  if (graphics) {
    live = plugin;
    const dispose = plugin.dispose.bind(plugin);
    const root = { dispose: () => plugin.dispose() };
    plugin.dispose = (...args) => {
      if (live === plugin) live = undefined;
      roots()?.delete(root);
      dispose(...args);
    };
    // a file that leaves it: disposed after the file by the shared setup (`vitest.setup.ts`, its roots), not left to
    // fail the worker's next file
    roots()?.add(root);
  }
  return plugin;
}

/** The pipelines `graphics` compiles from here on (those with `isHeld` labels) held back until the returned function is called */
export function holdPipelines(graphics: unknown, isHeld: (label: string) => boolean = () => true) {
  const { device } = graphics as { device: GPUDevice };
  const create = device.createRenderPipelineAsync;
  let release = () => {};
  const held = new Promise<void>((resolve) => (release = resolve));
  device.createRenderPipelineAsync = (descriptor) =>
    isHeld(descriptor.label ?? '') ? held.then(() => create.call(device, descriptor)) : create.call(device, descriptor);
  return () => {
    device.createRenderPipelineAsync = create;
    release();
  };
}

/** the setup's registry of what a test file leaves (`vitest.setup.ts`): disposed after the file */
const roots = () =>
  (
    globalThis as {
      [k: symbol]: { add(r: { dispose(): void }): void; delete(r: object): void } | undefined;
    }
  )[Symbol.for('molstar.test.rootScopes')];

/** the plugin on the shared context, till it is disposed (`createWebGPUPlugin`) */
let live: HeadlessPluginContext | undefined;
