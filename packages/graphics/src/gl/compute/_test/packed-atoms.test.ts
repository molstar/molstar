/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import type { ComputeContext, StorageBuffer } from '../../compute.js';
import { createPackedAtomStore, type PackedAtoms } from '../packed-atoms.js';

/** Storage buffers in memory, the bytes written to them counted */
function createCompute(maxStorageBufferSize: number) {
  const live = new Set<object>();
  const stats = { written: 0, live };
  const createBuffer = (byteLength: number) => {
    const bytes = new Uint8Array(byteLength);
    const buffer = {
      byteLength,
      bytes,
      write: (data: ArrayBufferView, offset = 0) => {
        stats.written += data.byteLength;
        bytes.set(new Uint8Array(data.buffer, data.byteOffset, data.byteLength), offset);
      },
      copyTo: (target: { bytes: Uint8Array }, src = 0, dst = 0, length = byteLength) =>
        target.bytes.set(bytes.subarray(src, src + length), dst),
      destroy: () => live.delete(buffer),
    };
    live.add(buffer);
    return buffer;
  };
  const compute = { maxStorageBufferSize, createBuffer, ownsBuffer: (b: object) => live.has(b) };
  return { compute: compute as unknown as ComputeContext, stats };
}

/** `count` atoms, all their values `value` */
function createAtoms(count: number, value: number): PackedAtoms {
  const data = new Int16Array(count * 4).fill(value);
  return { count, data, origin: Vec3(), scale: 1, radii: new Float32Array(1) };
}

const firstValue = (buffer: StorageBuffer, start: number) =>
  new Int16Array((buffer as unknown as { bytes: Uint8Array }).bytes.buffer)[start * 4];

describe('packed atoms kept on the GPU', () => {
  it('uploads each once, kept as the buffer grows', () => {
    const { compute, stats } = createCompute(1 << 24);
    const store = createPackedAtomStore();
    const a = createAtoms(1000, 1);
    const b = createAtoms(200_000, 2);
    const first = store.get(compute, [a, a])!;
    expect(first.starts).toEqual([0, 0]);
    expect(first.buffer.byteLength).toBe(1 << 20);
    expect(stats.written).toBe(8000);
    const second = store.get(compute, [b, a])!;
    // told apart without printing them where it fails
    expect(second.buffer === first.buffer).toBe(false);
    expect(second.starts).toEqual([1000, 0]);
    expect(stats.written).toBe(8000 + 1_600_000);
    expect(firstValue(second.buffer, 0)).toBe(1);
    expect(firstValue(second.buffer, 1000)).toBe(2);
    expect(stats.live.size).toBe(1);
    store.dispose();
    expect(stats.live.size).toBe(0);
  });

  it('has none where they do not fit, what it holds kept', () => {
    const { compute } = createCompute(1 << 20);
    const store = createPackedAtomStore();
    const a = createAtoms(100_000, 1);
    expect(store.get(compute, [a])).toBeDefined();
    expect(store.get(compute, [createAtoms(100_000, 2)])).toBeUndefined();
    expect(store.get(compute, [a])!.starts).toEqual([0]);
  });

  it('lets go of what is not used once half of it, and starts again on another context', () => {
    const { compute, stats } = createCompute(1 << 24);
    const store = createPackedAtomStore();
    const a = createAtoms(100, 1);
    const b = createAtoms(150, 2);
    store.get(compute, [a, b]);
    store.trim((data) => data === b.data);
    expect(stats.live.size).toBe(1);
    store.trim((data) => data === a.data);
    expect(stats.live.size).toBe(0);
    store.get(compute, [b]);
    const other = createCompute(1 << 24);
    const { buffer, starts } = store.get(other.compute, [a])!;
    expect(starts).toEqual([0]);
    expect(firstValue(buffer, 0)).toBe(1);
  });

  it('makes none once disposed, again once cleared', () => {
    const { compute, stats } = createCompute(1 << 24);
    const store = createPackedAtomStore();
    const a = createAtoms(100, 1);
    store.get(compute, [a]);
    store.clear();
    expect(stats.live.size).toBe(0);
    expect(store.get(compute, [a])!.starts).toEqual([0]);
    store.dispose();
    expect(store.get(compute, [a])).toBeUndefined();
    expect(stats.live.size).toBe(0);
    expect(store.getByteCount()).toBe(0);
  });
});
