/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { createWebGPUContext, requestWebGPUDevice, type WebGPUContext } from '@molstar/graphics/gl/contexts/webgpu';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import type { HeadlessScreenshotHelperOptions } from '@molstar/engine-headless/screenshot';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import type { PluginSpec } from '@molstar/engine/spec';
import type { PendingWork } from '@molstar/graphics/gl/pending-work';
import { WebGPU } from './webgpu-module.js';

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
  const { own, ...rest } = options;
  const graphics = own || rest.webgpu ? undefined : await getSharedContext();
  if (graphics) {
    if (live) {
      throw new Error(
        'a plugin on the shared WebGPU context is not disposed yet: one at a time (its drawing buffer), else `own`',
      );
    }
    // what an earlier plugin left: its work done, its errors not this one's
    await whenReadyWithin(graphics, "an earlier plugin's work on the shared context");
    graphics.takeErrors();
  }
  const plugin = await HeadlessPluginContext.create({ webgpu: WebGPU.module! }, spec, size, {
    ...rest,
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

/**
 * A frame of the plugin's image pass drawn for what it makes, not read: pipelines compile in the background, and a
 * frame drawn before they are ready skips draws. At one sample, not the pass' own (16 by default, the scene drawn once
 * each): on a software renderer (CI's) the frames are a test's time, and this one is half of them otherwise
 */
export async function warmImagePass(
  plugin: Awaited<ReturnType<typeof createWebGPUPlugin>>,
  size: { width: number; height: number },
) {
  const { imagePass } = plugin.renderer;
  const { multiSample } = imagePass.props;
  imagePass.setProps({ multiSample: { ...multiSample, mode: 'off' } });
  try {
    await plugin.getImageRaw(size);
  } finally {
    imagePass.setProps({ multiSample });
  }
}

/** The pipelines `graphics` compiles from here on held back until the returned function is called */
export function holdPipelines(graphics: unknown) {
  const { device } = graphics as { device: GPUDevice };
  const create = device.createRenderPipelineAsync;
  let release = () => {};
  const held = new Promise<void>((resolve) => (release = resolve));
  device.createRenderPipelineAsync = (descriptor) => held.then(() => create.call(device, descriptor));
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
