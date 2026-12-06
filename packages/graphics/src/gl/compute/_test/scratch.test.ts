/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it, vi } from 'vitest';
import type { ComputeContext, StorageBuffer } from '../../compute.js';
import { getScratchBuffer, releaseScratchBuffers } from '../scratch.js';

/** A compute context whose buffers note their destruction */
function fakeCompute() {
  const buffers: (StorageBuffer & { destroyed: boolean })[] = [];
  const compute = {
    createBuffer: (byteLength: number) => {
      const buffer = {
        byteLength,
        destroyed: false,
        destroy: () => {
          buffer.destroyed = true;
        },
      } as unknown as StorageBuffer & { destroyed: boolean };
      buffers.push(buffer);
      return buffer;
    },
  } as unknown as ComputeContext;
  return { compute, buffers };
}

describe('scratch buffers', () => {
  it('keeps a buffer per key between calls, released a few seconds after its last use', () => {
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout', 'performance'] });
    const { compute, buffers } = fakeCompute();
    const a = getScratchBuffer(compute, 'a', 64);
    expect(getScratchBuffer(compute, 'a', 32)).toBe(a);
    vi.advanceTimersByTime(2000);
    expect(getScratchBuffer(compute, 'a', 64)).toBe(a);
    vi.advanceTimersByTime(2000);
    expect(buffers[0].destroyed).toBe(false);
    vi.advanceTimersByTime(1500);
    expect(buffers[0].destroyed).toBe(true);
    expect(getScratchBuffer(compute, 'a', 64)).not.toBe(a);
  });

  it('releases every buffer of a context at once when asked, made again by the next call', () => {
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout', 'performance'] });
    const { compute, buffers } = fakeCompute();
    const other = fakeCompute();
    const a = getScratchBuffer(compute, 'a', 64);
    getScratchBuffer(compute, 'b', 128);
    const kept = getScratchBuffer(other.compute, 'a', 64);
    releaseScratchBuffers(compute);
    expect(buffers.map((b) => b.destroyed)).toEqual([true, true]);
    expect(getScratchBuffer(other.compute, 'a', 64)).toBe(kept);
    // the released buffers' timers cleared: a new buffer of the key not released by them
    const again = getScratchBuffer(compute, 'a', 64);
    expect(again).not.toBe(a);
    vi.advanceTimersByTime(2000);
    expect((again as StorageBuffer & { destroyed: boolean }).destroyed).toBe(false);
    releaseScratchBuffers(other.compute);
  });
});
