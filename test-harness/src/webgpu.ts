/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// Dawn's Node.js bindings (the `webgpu` module) in tests (_spec §9): one instance a process, never collected, on the
// high-performance GPU.

const Instances = Symbol.for('molstar.test.webgpuInstances');

interface Instance {
  requestAdapter?(options?: { powerPreference?: string }): Promise<unknown>;
}

/** `gpu`, its adapter the high-performance one where a request names no preference */
function preferHighPerformance<T extends Instance>(gpu: T): T {
  const request = gpu.requestAdapter?.bind(gpu);
  if (!request) return gpu;
  const requestAdapter: Instance['requestAdapter'] = (options) =>
    request({ ...options, powerPreference: options?.powerPreference ?? 'high-performance' });
  Object.defineProperty(gpu, 'requestAdapter', { value: requestAdapter, configurable: true });
  return gpu;
}

/**
 * `module` whose `create` gives one instance per list of options for the process' life. Why: a Dawn instance is freed
 * once nothing references what `create` gave, though its device may still run (a read pending as the device is
 * destroyed): the process then crashes or hangs, at a collection, in whichever test is running.
 *
 * Its adapter is the high-performance one unless asked otherwise. Why: over a remote desktop Windows' default is its
 * software renderer, where the sphere raster's kernel compiles for some 100 s and the tests time out.
 */
export function keepWebGPUInstances<M extends { create(options: string[]): object }>(module: M): M {
  // on the global: an isolated file, or one that resets its modules, keeps the instance there is
  const kept = ((globalThis as { [Instances]?: Map<string, object> })[Instances] ??= new Map());
  const create = (options: string[]) => {
    const key = JSON.stringify(options);
    let instance = kept.get(key);
    if (!instance) kept.set(key, (instance = preferHighPerformance(module.create(options))));
    return instance;
  };
  return { ...module, create };
}
