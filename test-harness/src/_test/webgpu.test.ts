/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import { keepWebGPUInstances } from '../webgpu.js';

const Kept = Symbol.for('molstar.test.webgpuInstances');
const g = globalThis as { [Kept]?: unknown };
const before = g[Kept];
afterEach(() => {
  g[Kept] = before;
});

describe('keepWebGPUInstances', () => {
  it('makes one instance per list of options, also for a module loaded again, and keeps the rest of the module', () => {
    g[Kept] = undefined;
    const create = vi.fn((_: string[]) => ({}));
    const module = { create, globals: { a: 1 } };
    const kept = keepWebGPUInstances(module);
    const gpu = kept.create([]);
    expect(kept.create([])).toBe(gpu);
    expect(keepWebGPUInstances({ ...module }).create([])).toBe(gpu);
    expect(kept.create(['backend=null'])).not.toBe(gpu);
    expect(create).toHaveBeenCalledTimes(2);
    expect(kept.globals).toBe(module.globals);
  });

  it('asks for the high-performance adapter, once wrapped however often, unless a request names another', async () => {
    g[Kept] = undefined;
    const requestAdapter = vi.fn(async (_?: object) => ({}));
    const module = { create: (_: string[]) => ({ requestAdapter }) };
    await keepWebGPUInstances(module).create([]).requestAdapter();
    const gpu = keepWebGPUInstances(module).create([]);
    await gpu.requestAdapter({ featureLevel: 'core' });
    await gpu.requestAdapter({ powerPreference: 'low-power' });
    expect(requestAdapter.mock.calls).toEqual([
      [{ powerPreference: 'high-performance' }],
      [{ featureLevel: 'core', powerPreference: 'high-performance' }],
      [{ powerPreference: 'low-power' }],
    ]);
  });
});
