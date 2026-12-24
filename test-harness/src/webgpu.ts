/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Dawn's Node.js bindings (the `webgpu` module) in tests (_spec §9): one instance a process, never collected.

const Instances = Symbol.for('molstar.test.webgpuInstances');

/**
 * `module` whose `create` gives one instance per list of options for the process' life. Why: a Dawn instance is freed
 * once nothing references what `create` gave, though its device may still run (a read pending as the device is
 * destroyed): the process then crashes or hangs, at a collection, in whichever test is running.
 */
export function keepWebGPUInstances<M extends { create(options: string[]): object }>(module: M): M {
  // on the global: an isolated file, or one that resets its modules, keeps the instance there is
  const kept = ((globalThis as { [Instances]?: Map<string, object> })[Instances] ??= new Map());
  const create = (options: string[]) => {
    const key = JSON.stringify(options);
    let instance = kept.get(key);
    if (!instance) kept.set(key, (instance = module.create(options)));
    return instance;
  };
  return { ...module, create };
}
