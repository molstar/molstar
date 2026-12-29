/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it, vi } from 'vitest';
import type { ComputeContext, StorageBuffer } from '../../compute.js';
import type { Texture } from '../../texture.js';
import {
  getScratchBuffer,
  noteScratchTexture,
  releaseScratchBuffer,
  releaseScratchBuffers,
  ScratchIdleMs,
} from '../scratch.js';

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

/** A texture that notes the sizes it is defined to */
function fakeTexture() {
  const sizes: number[][] = [];
  const texture = { define: (...size: number[]) => void sizes.push(size) } as unknown as Texture;
  return { texture, sizes };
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

  it('releases the buffer of one key at once when asked, the others kept', () => {
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout', 'performance'] });
    const { compute, buffers } = fakeCompute();
    releaseScratchBuffer(compute, 'a');
    getScratchBuffer(compute, 'a', 64);
    const b = getScratchBuffer(compute, 'b', 128);
    vi.advanceTimersByTime(ScratchIdleMs - 1000);
    releaseScratchBuffer(compute, 'a');
    expect(buffers.map((x) => x.destroyed)).toEqual([true, false]);
    expect(getScratchBuffer(compute, 'b', 64)).toBe(b);
    // its timer cleared: a new one of the key kept as long as any
    getScratchBuffer(compute, 'a', 64);
    vi.advanceTimersByTime(ScratchIdleMs - 1000);
    expect(buffers.map((x) => x.destroyed)).toEqual([true, false, false]);
    releaseScratchBuffers(compute);
  });

  it("lets a texture's storage go once unused as long, or at once when asked, noted again by a later use", () => {
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout', 'performance'] });
    const { compute } = fakeCompute();
    const a = fakeTexture();
    const b = fakeTexture();
    noteScratchTexture(compute, a.texture);
    vi.advanceTimersByTime(ScratchIdleMs - 1000);
    noteScratchTexture(compute, a.texture);
    noteScratchTexture(compute, b.texture);
    vi.advanceTimersByTime(ScratchIdleMs - 500);
    expect(a.sizes).toEqual([]);
    vi.advanceTimersByTime(500);
    expect(a.sizes).toEqual([[1, 1, 1]]);
    expect(b.sizes).toEqual([[1, 1, 1]]);
    // not again while nothing uses it
    vi.advanceTimersByTime(2 * ScratchIdleMs);
    expect(a.sizes.length).toBe(1);

    noteScratchTexture(compute, a.texture);
    releaseScratchBuffers(compute);
    expect(a.sizes.length).toBe(2);
    expect(b.sizes.length).toBe(1);
    // its timer cleared
    vi.advanceTimersByTime(2 * ScratchIdleMs);
    expect(a.sizes.length).toBe(2);
  });
});
