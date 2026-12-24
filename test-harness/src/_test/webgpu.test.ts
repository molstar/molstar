/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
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
});
