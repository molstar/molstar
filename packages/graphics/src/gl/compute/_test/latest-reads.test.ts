/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import type { StorageBuffer } from '../../compute.js';
import { createCullReads, createLatestReads, getCullKind } from '../latest-reads.js';
import { createFakeBuffers } from './fake-buffers.js';

const range = (buffer: StorageBuffer, byteOffset = 0, byteLength = buffer.byteLength - byteOffset) => ({
  buffer,
  byteOffset,
  byteLength,
});

describe('what the last cull of a kind of view wrote', () => {
  function create(getWaitMs?: () => number, isEvery = false) {
    const buffers = createFakeBuffers();
    const taken: number[][] = [];
    const reader = createLatestReads(buffers.compute, buffers.pending, { label: 'test', isEvery, getWaitMs });
    const buffer = buffers.createBuffer(8);
    /** a cull that writes `value` */
    const cull = (value: number, isUrgent = false) => {
      buffer.words.fill(value);
      reader.offer([range(buffer)], ([data]) => taken.push([...new Uint32Array(data)]), isUrgent);
    };
    return { ...buffers, buffers, taken, reader, buffer, cull };
  }

  it('is read after the step it is offered in, and asks for no frame', async () => {
    const { cull, reads, taken, land, pending, buffer } = create();
    let settled = 0;
    pending.settled.subscribe(() => ++settled);
    cull(1);
    // its later phases and batch write it too
    buffer.words[1] = 2;
    expect(reads.length).toBe(0);
    await Promise.resolve();
    expect(reads.length).toBe(1);
    await land();
    expect(taken).toEqual([[1, 2]]);
    expect(settled).toBe(0);
    expect(pending.trackedCount).toBe(0);
  });

  it('is the last one: those culled while a read is under way are replaced', async () => {
    const { cull, reads, taken, land } = create();
    for (let i = 1; i <= 4; ++i) {
      cull(i);
      await Promise.resolve();
    }
    expect(reads.length).toBe(1);
    await land();
    // the last read once the first landed
    expect(taken).toEqual([[1, 1]]);
    expect(reads.length).toBe(1);
    await land();
    expect(taken).toEqual([
      [1, 1],
      [4, 4],
    ]);
    expect(reads.length).toBe(0);
  });

  it('is copied before another cull writes the same buffer, and read from the copy', async () => {
    const { cull, reader, buffer, buffers, taken, land } = create();
    cull(1);
    reader.keep();
    reader.keep();
    expect(buffers.copies).toBe(1);
    buffer.words.fill(7);
    await Promise.resolve();
    await land();
    expect(taken).toEqual([[1, 1]]);
  });

  it('is read from several places at once, of the same cull', async () => {
    const { reader, buffers, land } = create();
    const a = buffers.createBuffer(16);
    const b = buffers.createBuffer(4);
    a.words.set([1, 2, 3, 4]);
    b.words.set([5]);
    let taken: number[][] = [];
    const offer = () =>
      reader.offer([range(a, 4, 8), range(b)], (data) => (taken = data.map((d) => [...new Uint32Array(d)])));
    offer();
    await Promise.resolve();
    await land();
    expect(taken).toEqual([[2, 3], [5]]);
    taken = [];
    offer();
    reader.keep();
    a.words.fill(0);
    await Promise.resolve();
    await land();
    expect(taken).toEqual([[2, 3], [5]]);
  });

  it('is forgotten where its buffer is destroyed before it is read', async () => {
    const { cull, reader, buffer, reads, pending } = create();
    cull(1);
    buffer.destroy();
    await Promise.resolve();
    expect(reads.length).toBe(0);
    await pending.whenQuietSettled();
    cull(2);
    reader.keep();
    await Promise.resolve();
    expect(reads.length).toBe(0);
  });

  it('is every one of an image: a cull before the next, read at once', async () => {
    const { cull, reader, reads, taken, land } = create(undefined, true);
    cull(1);
    reader.keep();
    cull(2);
    reader.keep();
    cull(3);
    await Promise.resolve();
    expect(reads.length).toBe(3);
    await land();
    expect(taken).toEqual([
      [1, 1],
      [2, 2],
      [3, 3],
    ]);
  });

  it('is waited for as quiet work until it is taken, or replaced', async () => {
    const { cull, taken, land, pending } = create();
    cull(1);
    let isReady = false;
    void pending.whenReady().then(() => (isReady = true));
    expect(pending.isReady()).toBe(true);
    await Promise.resolve();
    expect(isReady).toBe(false);
    await land();
    expect(taken.length).toBe(1);
    expect(isReady).toBe(true);
    cull(2);
    const replaced = pending.whenQuietSettled();
    cull(3);
    await replaced;
    expect(taken.length).toBe(1);
  });

  it('is read on after one that could not be taken in', async () => {
    const error = vi.spyOn(console, 'error').mockImplementation(() => {});
    const { reader, buffer, cull, taken, land, pending } = create();
    reader.offer([range(buffer)], () => {
      throw new Error('failed');
    });
    await Promise.resolve();
    await land();
    await pending.whenQuietSettled();
    expect(error).toHaveBeenCalledWith("'test' failed", expect.any(Error));
    cull(1);
    await Promise.resolve();
    await land();
    expect(taken).toEqual([[1, 1]]);
    error.mockRestore();
  });

  it('is nothing after the destroy', async () => {
    const { cull, reader, reads, taken, land } = create();
    cull(1);
    await Promise.resolve();
    cull(2);
    reader.destroy();
    await land();
    expect(taken).toEqual([]);
    expect(reads.length).toBe(0);
  });

  describe('once a while', () => {
    beforeEach(() => void vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout', 'performance', 'hrtime'] }));
    afterEach(() => void vi.useRealTimers());

    it('is read where it is once its time has come, a view at rest since', async () => {
      const { cull, reads, taken, land, buffers } = create(() => 100);
      cull(1);
      await Promise.resolve();
      await land();
      expect(taken).toEqual([[1, 1]]);
      cull(2);
      await Promise.resolve();
      cull(3);
      await Promise.resolve();
      expect(reads.length).toBe(0);
      vi.advanceTimersByTime(99);
      expect(reads.length).toBe(0);
      vi.advanceTimersByTime(2);
      expect(reads.length).toBe(1);
      await land();
      expect(taken).toEqual([
        [1, 1],
        [3, 3],
      ]);
      expect(buffers.copies).toBe(0);
    });

    // no frame depends on it, but who waits for what is known of the last frame waits for it too
    it('is read without the wait once it is waited for, not before the step it is offered in ended', async () => {
      const { cull, reads, taken, land, pending, buffer } = create(() => 100);
      cull(1);
      await Promise.resolve();
      await land();
      for (const isLater of [true, false]) {
        const n = taken.length;
        cull(2);
        if (isLater) {
          await Promise.resolve();
          expect(reads.length).toBe(0);
        }
        expect(pending.isReady()).toBe(true);
        let isReady = false;
        const waiting = pending.whenReady().then(() => (isReady = true));
        expect(reads.length).toBe(isLater ? 1 : 0);
        // (a later phase of the step)
        if (!isLater) buffer.words[1] = 3;
        await Promise.resolve();
        expect(reads.length).toBe(1);
        expect(isReady).toBe(false);
        await land();
        await waiting;
        expect(taken.slice(n)).toEqual([[2, isLater ? 2 : 3]]);
      }
      // one under way: the next as it landed
      cull(4, true);
      await Promise.resolve();
      cull(5);
      const waiting = pending.whenReady();
      await Promise.resolve();
      await land();
      expect(reads.length).toBe(1);
      await land();
      await waiting;
      expect(taken.slice(-2)).toEqual([
        [4, 4],
        [5, 5],
      ]);
    });

    it('is read without the wait where it is urgent', async () => {
      const { cull, reads, land, taken } = create(() => 100);
      cull(1);
      await Promise.resolve();
      await land();
      cull(2, true);
      await Promise.resolve();
      expect(reads.length).toBe(1);
      await land();
      expect(taken.length).toBe(2);
      // the timer of an earlier one finds nothing left
      vi.advanceTimersByTime(200);
      expect(reads.length).toBe(0);
    });

    it('is as urgent as the one it takes the place of unread', async () => {
      const { cull, reads, land, taken } = create(() => 100);
      cull(1);
      await Promise.resolve();
      // one under way
      cull(2, true);
      cull(3);
      await Promise.resolve();
      expect(reads.length).toBe(1);
      await land();
      expect(reads.length).toBe(1);
      await land();
      expect(taken).toEqual([
        [1, 1],
        [3, 3],
      ]);
      // read since: the next waits again
      cull(4);
      await Promise.resolve();
      expect(reads.length).toBe(0);
    });
  });
});

describe('what the culls of several kinds of views wrote', () => {
  function create() {
    const buffers = createFakeBuffers();
    const taken: string[] = [];
    const reads = createCullReads(buffers.compute, buffers.pending, { label: 'test' });
    const buffer = buffers.createBuffer(4);
    const cull = (kind: 'frame' | 'view' | 'image', value: number) => {
      reads.turn(kind);
      buffer.words.fill(value);
      reads.offer(kind, [range(buffer)], ([data]) => taken.push(`${kind} ${new Uint32Array(data)[0]}`));
    };
    return { ...buffers, buffers, taken, cull };
  }

  it('is each read, two taking turns in every frame', async () => {
    const { cull, taken, land } = create();
    cull('frame', 1);
    cull('view', 2);
    await Promise.resolve();
    await land();
    expect(taken).toEqual(['frame 1', 'view 2']);
  });

  it('is the last of a kind while its reads are under way', async () => {
    const { cull, taken, land } = create();
    for (let i = 0; i < 3; ++i) {
      cull('frame', i);
      cull('view', 10 + i);
      await Promise.resolve();
    }
    await land();
    await land();
    expect(taken).toEqual(['frame 0', 'view 10', 'frame 2', 'view 12']);
  });

  it('copies nothing while one kind alone is culled', async () => {
    const { cull, buffers, land } = create();
    for (let i = 0; i < 3; ++i) {
      cull('frame', i);
      await Promise.resolve();
      await land();
    }
    expect(buffers.copies).toBe(0);
  });

  it('is every one of an image', async () => {
    const { cull, taken, land } = create();
    cull('frame', 0);
    for (let i = 1; i < 4; ++i) cull('image', i);
    await Promise.resolve();
    await land();
    expect(taken.sort()).toEqual(['frame 0', 'image 1', 'image 2', 'image 3']);
  });

  it('is by the view: an image never a frame', () => {
    expect(getCullKind({ still: true }, true)).toBe('image');
    expect(getCullKind({ still: false }, true)).toBe('frame');
    expect(getCullKind({ still: false }, false)).toBe('view');
  });
});
