/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import type { InstancePoses } from '@molstar/core/math/geometry/instance-transforms';
import { Sphere3D } from '@molstar/core/math/geometry/primitives/sphere3d';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { type ComputeContext, type StorageBuffer, StorageViewAlignment } from '../../compute.js';
import { type CulledPoseSlots, CulledSegmentVec4s, CulledSlotsFlag } from '../../culled-data.js';
import type { CulledPoseExpander } from '../culled-poses.js';
import { createPoseHolder, getPoseSetStats, type PoseHolder, PoseSetLimits } from '../pose-sets.js';
import { getSceneGrid } from '../scene-cells.js';
import type { U32RunWriter } from '../u32-runs.js';

const RowWords = CulledSegmentVec4s * 4;
const Limits = { ...PoseSetLimits };
beforeEach(() => void vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] }));
afterEach(() => void Object.assign(PoseSetLimits, Limits));

/** a repeatable sequence of integers below `n` */
function createRandom(seed: number) {
  let state = seed;
  return (n: number) => {
    state = (Math.imul(state, 1664525) + 1013904223) >>> 0;
    return Math.floor((state / 2 ** 32) * n);
  };
}

/**
 * A compute context whose buffers have memory (`hasMemory`): what is written lands at once, copies and what kernels write
 * once submitted; in a host's frame (`frame`) that is after it
 */
function createCompute({ hasMemory = true, maxBytes = 2 ** 31 }) {
  const recorded: (() => void)[] = [];
  let isHostFrame = false;
  let submitCount = 0;
  const run = () => {
    submitCount += 1;
    for (const command of recorded.splice(0)) command();
  };
  const stats = { live: 0, bytes: 0, peak: 0, created: 0, copies: 0 };
  const memory = new Map<StorageBuffer, Uint32Array>();
  const record = (command: () => void) => {
    if (hasMemory) recorded.push(command);
  };
  const compute = {
    maxStorageBufferSize: maxBytes,
    createBuffer: (byteLength: number) => {
      const words = new Uint32Array(hasMemory ? byteLength / 4 : 0);
      let isDestroyed = false;
      const buffer = {
        byteLength,
        write: (data: ArrayBufferView, at = 0) => {
          expect(isDestroyed).toBe(false);
          expect(at + data.byteLength).toBeLessThanOrEqual(byteLength);
          if (hasMemory) words.set(new Uint32Array(data.buffer, data.byteOffset, data.byteLength / 4), at / 4);
        },
        copyTo: (target: StorageBuffer, from: number, to: number, length: number) => {
          expect(isDestroyed).toBe(false);
          stats.copies += 1;
          record(() => memory.get(target)!.set(words.subarray(from / 4, (from + length) / 4), to / 4));
        },
        destroy: () => {
          expect(isDestroyed).toBe(false);
          isDestroyed = true;
          stats.live -= 1;
          stats.bytes -= byteLength;
        },
      } as unknown as StorageBuffer;
      memory.set(buffer, words);
      stats.live += 1;
      stats.created += 1;
      stats.bytes += byteLength;
      stats.peak = Math.max(stats.peak, stats.bytes);
      return buffer;
    },
    createBufferView: (buffer: StorageBuffer, offset: number) => {
      expect(offset % StorageViewAlignment).toBe(0);
      const view = {
        byteLength: buffer.byteLength - offset,
        write: (data: ArrayBufferView, at = 0) => buffer.write(data, offset + at),
      } as unknown as StorageBuffer;
      memory.set(view, memory.get(buffer)!.subarray(offset / 4));
      return view;
    },
    submit: () => {
      if (!isHostFrame) run();
    },
    get submitCount() {
      return submitCount;
    },
  } as unknown as ComputeContext;
  // a slot's pose: words of its part and its place in it
  const ids = new Map<CulledPoseSlots['poses'], number>();
  const getPose = (part: CulledPoseSlots, i: number) => {
    if (!ids.has(part.poses)) ids.set(part.poses, ids.size + 1);
    return ids.get(part.poses)! * 1e5 + i;
  };
  return {
    compute,
    stats,
    hasMemory,
    memory,
    getPose,
    record,
    runWriter: {
      write: (buffer: StorageBuffer, runs: Parameters<U32RunWriter['write']>[1]) =>
        record(() => {
          for (const { word, count, start } of runs) memory.get(buffer)!.fill(start, word, word + count);
        }),
    } as unknown as U32RunWriter,
    expander: {
      expand: (layout: Parameters<CulledPoseExpander['expand']>[0], buffer: StorageBuffer) => {
        record(() => {
          const words = memory.get(buffer)!;
          for (const part of layout.poseSlots) {
            for (let i = 0; i < part.ids; ++i) {
              const at = (layout.slotFirst + part.base + 2 * i) * 4;
              words.fill(getPose(part, i), at, at + 8);
            }
          }
        });
        compute.submit();
      },
    } as unknown as CulledPoseExpander,
    /** `f` in a frame recorded into a host's encoder, submitted after it */
    hostFrame(f: () => void) {
      compute.submit();
      isHostFrame = true;
      f();
      isHostFrame = false;
      compute.submit();
    },
  };
}
type Compute = ReturnType<typeof createCompute>;

let objects = 0;
/** an object holding parts, its rows words that tell it, the part and the part's first slot */
function createObject({ compute, runWriter, expander, hasMemory, memory, getPose, record }: Compute) {
  const id = ++objects;
  const moves = { moved: 0, kept: 0 };
  let parts: readonly CulledPoseSlots[] = [];
  /** the slots as last written: a buffer of its own */
  let firsts: number[] = [];
  const getRow = (k: number) =>
    Uint32Array.from({ length: RowWords }, (_, i) => id * 1e6 + k * 1e4 + firsts[k] * 20 + i);
  const writeRows = () => {
    firsts = Array.from(holder.firsts);
    if (!hasMemory) return;
    const rows = new Uint32Array(holder.rowCount * RowWords);
    parts.forEach((_, k) => rows.set(getRow(k), holder.numbers[k] * RowWords));
    holder.data.write(rows, 16);
  };
  const holder: PoseHolder = createPoseHolder(compute, {
    expander,
    runWriter,
    dispatchItems: () => {},
    onMove: (moved) => {
      moves[moved ? 'moved' : 'kept'] += 1;
      if (!moved) expect(Array.from(holder.firsts)).toEqual(firsts);
      writeRows();
    },
  });
  /** what it reads in `data` is its parts' */
  const check = (data: StorageBuffer) => {
    const words = memory.get(data)!;
    const [numbers, , poses, flag] = words;
    expect(flag).toBe(CulledSlotsFlag);
    const floats = new Float32Array(words.buffer, words.byteOffset, words.length);
    parts.forEach((part, k) => {
      const [number, first] = [holder.numbers[k], firsts[k]];
      expect(words.subarray(4 + number * RowWords, 4 + (number + 1) * RowWords)).toEqual(getRow(k));
      for (let i = 0; i < part.ids; ++i) {
        if (floats[numbers * 4 + first + i] !== number) throw new Error(`the number of slot ${first + i}`);
        const pose = words.subarray((poses + 2 * (first + i)) * 4).subarray(0, 8);
        if (pose.some((w) => w !== getPose(part, i))) throw new Error(`the pose of slot ${first + i}`);
      }
    });
  };
  return {
    holder,
    moves,
    get parts() {
      return parts;
    },
    hold(next: readonly CulledPoseSlots[]) {
      const held = holder.hold(next);
      parts = held ? next : [];
      if (held) writeRows();
      return held;
    },
    check() {
      if (parts.length > 0) check(holder.data);
    },
    /** drawn: the data bound now, read as the commands run, by the slots written until then */
    draw() {
      if (parts.length === 0) return;
      const { data } = holder;
      record(() => check(data));
    },
  };
}

const center = Vec3();
/** `counts` copies of parts of a list, one after another */
function createParts(counts: readonly number[], positions?: Float32Array, source?: object): CulledPoseSlots[] {
  positions ??= new Float32Array(counts.reduce((n, c) => n + c, 0) * 3);
  let first = 0;
  return counts.map((ids) => {
    const poses = { positions, center, first, source } as unknown as InstancePoses;
    first += ids;
    return { poses, similarity: undefined, ids, base: 0 };
  });
}
/** what an object's data of its own takes: a row a part, a number and a pose a copy */
const getOwnBytes = (parts: readonly CulledPoseSlots[]) =>
  parts.reduce((n, p) => n + p.ids * 36, parts.length * CulledSegmentVec4s * 16);

describe('poses held once by the objects that place the same', () => {
  it('keeps what each reads through what the others take and let go, in frames of a host too', () => {
    // small sets made smaller too, room for one object at first
    Object.assign(PoseSetLimits, { trimBytes: 1, blocks: 1 });
    const gpu = createCompute({});
    const lists = [createParts([90, 5, 41, 7, 37, 1]), createParts([12, 60, 60, 3])];
    const users = Array.from({ length: 5 }, () => createObject(gpu));
    const random = createRandom(7);
    const count = (key: 'moved' | 'kept') => users.reduce((n, { moves }) => n + moves[key], 0);
    let shared = 0;
    let trimmed = 0;
    let trimMoved = 0;
    for (let step = 0; step < 600; ++step) {
      const take = (of = users) => {
        const next = random(6) === 0 ? [] : lists[random(4) === 0 ? 1 : 0].filter(() => random(3) > 0);
        // in an order of its own
        for (let i = next.length - 1; i > 0; --i) {
          const j = random(i + 1);
          [next[i], next[j]] = [next[j], next[i]];
        }
        of[random(of.length)].hold(next);
      };
      if (random(3) === 0) {
        gpu.hostFrame(() => {
          // a canvas's drawn, then another's changed, then drawn
          const [a, b] = [users.slice(0, 2), users.slice(2)];
          if (random(2) === 0) take(a);
          for (const u of a) u.draw();
          for (let i = random(4); i >= 0; --i) take(b);
          for (const u of b) u.draw();
        });
      } else take();
      for (const u of users) u.check();
      // the slots of what is held moved as a set is made smaller alone
      expect(count('moved')).toBe(trimMoved);
      if (random(4) === 0) {
        const { bytes } = gpu.stats;
        vi.advanceTimersByTime(PoseSetLimits.trimIdleMs);
        for (const u of users) u.check();
        if (gpu.stats.bytes < bytes) trimmed += 1;
        trimMoved = count('moved');
      }
      const stats = getPoseSetStats(gpu.compute);
      expect(gpu.stats.live).toBe(stats.length);
      const held = users.filter((u) => u.parts.length > 0);
      expect(stats.reduce((n, s) => n + s.holders, 0)).toBe(held.length);
      const slots = held.reduce((n, u) => n + u.parts.reduce((m, p) => m + p.ids, 0), 0);
      const used = stats.reduce((n, s) => n + s.used, 0);
      expect(used).toBeLessThanOrEqual(slots);
      if (used < slots) shared += 1;
    }
    // each way a set is made again, and sharing, were met
    expect(count('moved')).toBeGreaterThan(5);
    expect(count('kept')).toBeGreaterThan(20);
    expect(shared).toBeGreaterThan(300);
    expect(trimmed).toBeGreaterThan(5);
    for (const u of users) u.hold([]);
    expect(getPoseSetStats(gpu.compute)).toEqual([]);
    expect(gpu.stats.live).toBe(0);
  });

  it('copies nothing for a list posed anew each frame, two sets at most in memory', () => {
    const gpu = createCompute({ hasMemory: false });
    const counts = new Array<number>(300).fill(5000);
    const positions = new Float32Array(300 * 5000 * 3);
    const [all, some] = [createObject(gpu), createObject(gpu)];
    let set = 0;
    for (let frame = 0; frame < 4; ++frame) {
      // the array written in place
      const parts = createParts(counts, positions, {});
      all.hold(parts);
      some.hold(parts.filter((_, i) => i % 2 === 0));
      expect(getPoseSetStats(gpu.compute)).toMatchObject([{ holders: 2, used: 300 * 5000 }]);
      set = Math.max(set, gpu.stats.bytes);
    }
    expect(gpu.stats).toMatchObject({ live: 1, created: 4, copies: 0 });
    expect(gpu.stats.peak).toBeLessThanOrEqual(2 * set);
    expect(set).toBeLessThan(300 * 5000 * 36 * 1.05);
    expect([all.moves, some.moves]).toEqual([
      { moved: 0, kept: 0 },
      { moved: 0, kept: 0 },
    ]);
  });

  it("is one for a list's layers whichever is made first, those of some targets alone too", () => {
    const gpu = createCompute({ hasMemory: false });
    const parts = createParts([200_000, 150_000, 100_000, 50_000]);
    const [traced, others] = [parts.slice(0, 2), parts.slice(2)];
    // a cartoon's tubes, the spheres of what has no trace, a surface of both
    const objects = [traced, others, parts].map((p) => {
      const object = createObject(gpu);
      expect(object.hold(p)).toBe(true);
      return object;
    });
    expect(getPoseSetStats(gpu.compute)).toMatchObject([{ holders: 3, used: 500_000, capacity: 500_000 }]);
    // another copy of each: the poses of a frame written in place, not beside those shown
    objects[1].hold(createParts([200_000, 150_000, 100_000, 50_000], parts[0].poses.positions as Float32Array, {}));
    expect(getPoseSetStats(gpu.compute)).toMatchObject([{ holders: 2 }, { holders: 1, used: 500_000 }]);
  });

  it('is made smaller a while after an object let go of most of it', () => {
    const gpu = createCompute({ hasMemory: false });
    const parts = createParts([200_000, 50_000, 10_000]);
    const [all, some, few] = [createObject(gpu), createObject(gpu), createObject(gpu)];
    all.hold(parts);
    some.hold(parts.slice(1));
    few.hold(parts.slice(2));
    const [{ capacity, bytes }] = getPoseSetStats(gpu.compute);
    all.holder.release();
    vi.advanceTimersByTime(PoseSetLimits.trimIdleMs - 1);
    // let go of again meanwhile: from then on
    few.holder.release();
    vi.advanceTimersByTime(PoseSetLimits.trimIdleMs - 1);
    expect(getPoseSetStats(gpu.compute)).toMatchObject([{ used: 60_000, capacity, bytes }]);
    vi.advanceTimersByTime(1);
    expect(getPoseSetStats(gpu.compute)).toMatchObject([{ holders: 1, used: 60_000, capacity: 60_000 }]);
    expect(some.moves).toEqual({ moved: 1, kept: 0 });
    // under half free, or little: as it is
    some.hold(parts.slice(1, 2));
    vi.runAllTimers();
    expect(getPoseSetStats(gpu.compute)).toMatchObject([{ used: 50_000, capacity: 60_000 }]);
    // let go of with the last
    some.hold(parts.slice(2));
    some.holder.release();
    vi.runAllTimers();
    expect(gpu.stats.live).toBe(0);
  });

  it('holds the cells of the poses once, each written by the first to have it', () => {
    const gpu = createCompute({});
    const { memory, compute } = gpu;
    const grid = (x: number) => getSceneGrid([Sphere3D.create(Vec3.create(x, 0, 0), 100)], [1], [600], 600, 10);
    const parts = createParts([300, 200, 100, 400]);
    const [a, b, c] = [createObject(gpu), createObject(gpu), createObject(gpu)];
    /** what the caller writes: a word a slot by its part */
    const build = (o: ReturnType<typeof createObject>, x = 0) => {
      const { grid: of, placed, bit } = o.holder.holdCells(grid(x))!;
      const cells = memory.get(o.holder.cells!)!;
      o.parts.forEach(({ ids }, k) => {
        if (!placed[k]) cells.fill(parts.indexOf(o.parts[k]) + 1, o.holder.firsts[k], o.holder.firsts[k] + ids);
      });
      return { of, placed, bit };
    };
    const check = (o: ReturnType<typeof createObject>) => {
      const cells = memory.get(o.holder.cells!)!;
      o.parts.forEach(({ ids }, k) => {
        const of = cells.subarray(o.holder.firsts[k], o.holder.firsts[k] + ids);
        expect(new Set(of)).toEqual(new Set([parts.indexOf(o.parts[k]) + 1]));
      });
    };
    a.hold(parts.slice(0, 2));
    b.hold(parts.slice(0, 2));
    expect(a.holder.particles).toBe(1000);
    const first = build(a);
    expect(first.placed).toEqual([false, false]);
    const second = build(b, 5);
    expect(second.placed).toEqual([true, true]);
    expect(second.of).toBe(first.of);
    expect(b.holder.cells).toBe(a.holder.cells);
    expect([first.bit, second.bit]).toEqual([24, 25]);

    // the set grown for another: what was written kept, in one buffer still
    const before = a.holder.cells;
    c.hold(parts.slice(0, 4));
    expect(a.holder.cells).not.toBe(before);
    compute.submit();
    expect(build(c).placed).toEqual([true, true, false, false]);
    for (const o of [a, b, c]) check(o);

    // of a grid far from it: others', theirs as they were
    expect(build(c, 1000).placed).toEqual([false, false, false, false]);
    expect(c.holder.cells).not.toBe(a.holder.cells);
    expect(b.holder.cells).toBe(a.holder.cells);
    for (const o of [a, b, c]) check(o);

    // made smaller, the slots moved: let go
    Object.assign(PoseSetLimits, { trimBytes: 1 });
    a.holder.release();
    c.hold(parts.slice(1, 2));
    b.hold(parts.slice(1, 2));
    vi.runAllTimers();
    expect(b.moves.moved).toBe(1);
    expect([b.holder.cells, c.holder.cells]).toEqual([undefined, undefined]);
    expect(build(b).placed).toEqual([false]);
    check(b);

    // made smaller, no slot moved: kept, in a smaller buffer
    b.holder.release();
    c.hold(parts.slice(1, 4));
    b.hold(parts.slice(1, 2));
    build(c);
    expect(build(b).placed).toEqual([true]);
    c.holder.release();
    expect(getPoseSetStats(compute)).toMatchObject([{ holders: 1, used: 200, capacity: 700 }]);
    vi.runAllTimers();
    expect(getPoseSetStats(compute)).toMatchObject([{ holders: 1, used: 200, capacity: 200 }]);
    expect(b.moves.moved).toBe(1);
    compute.submit();
    expect(b.holder.cells!.byteLength).toBe(800);
    check(b);
    b.holder.release();
    c.holder.release();
    expect(gpu.stats.live).toBe(0);
  });

  // what a build reads is written ahead of commands not submitted: a second in one submission is the one of both
  it('has an object write again the cells it wrote in commands not submitted yet, those who read them told', () => {
    const gpu = createCompute({});
    const parts = createParts([200, 300, 100]);
    const grid = getSceneGrid([Sphere3D.create(Vec3(), 100)], [1], [600], 600, 10);
    const [a, b] = [createObject(gpu), createObject(gpu)];
    const getPlaced = (o: ReturnType<typeof createObject>) => o.holder.holdCells(grid)!.placed;
    b.hold(parts.slice(1));
    gpu.hostFrame(() => {
      expect(getPlaced(b)).toEqual([false, false]);
      a.hold(parts.slice(0, 2));
      expect(getPlaced(a)).toEqual([false, true]);
      expect(b.moves.moved).toBe(0);
      expect(getPlaced(a)).toEqual([false, true]);
      expect([a.moves.moved, b.moves.moved]).toEqual([0, 1]);
    });
    // submitted: there
    for (const o of [a, b, a]) expect(getPlaced(o)).toEqual([true, true]);
    expect([a.moves.moved, b.moves.moved]).toEqual([0, 1]);
    for (const o of [a, b]) o.holder.release();
    expect(gpu.stats.live).toBe(0);
  });

  it('gives eight objects a bit each of the words of their cells, none to more', () => {
    const gpu = createCompute({});
    const parts = createParts([300, 200]);
    const grid = getSceneGrid([Sphere3D.create(Vec3(), 100)], [1], [500], 500, 10);
    const objects = Array.from({ length: 9 }, () => createObject(gpu));
    for (const o of objects) o.hold(parts);
    const bits = objects.map((o) => o.holder.holdCells(grid)?.bit);
    expect(bits).toEqual([24, 25, 26, 27, 28, 29, 30, 31, undefined]);
    expect(objects[8].holder.cells).toBeUndefined();
    // asked again: its own; one let go: another's
    expect(objects[3].holder.holdCells(grid)!.bit).toBe(27);
    objects[2].holder.releaseCells();
    expect(objects[8].holder.holdCells(grid)).toMatchObject({ bit: 26, placed: [true, true] });
    for (const o of objects) o.holder.release();
    expect(gpu.stats.live).toBe(0);
  });

  it('takes no more than data of their own would, however many the parts', () => {
    for (const [targets, copies] of [
      [40_000, 1],
      [40_000, 3],
      [2000, 40],
      [3, 100_000],
    ]) {
      const gpu = createCompute({ hasMemory: false });
      const parts = createParts(new Array(targets).fill(copies));
      const own = getOwnBytes(parts);
      let bytes = 0;
      for (let k = 1; k <= 4; ++k) {
        expect(createObject(gpu).hold(parts)).toBe(true);
        // the least room for a block 256 bytes
        expect(gpu.stats.bytes).toBeLessThanOrEqual(k * (own * 1.04 + 256));
        // with another beside it more is shared than not
        if (k > 1) expect(gpu.stats.bytes - bytes).toBeLessThan(own * 0.75);
        bytes = gpu.stats.bytes;
      }
      // of the first ones, their numbers the least: as many rows as in data of its own
      const some = parts.slice(0, Math.ceil(targets * 0.4));
      expect(createObject(gpu).hold(some)).toBe(true);
      expect(gpu.stats.bytes - bytes).toBeLessThan(getOwnBytes(some) * 0.75);
      bytes = gpu.stats.bytes;
      // of the last part alone, its number the largest: a block of rows up to it is more than its slots
      expect(createObject(gpu).hold(parts.slice(-1))).toBe(copies * 36 > (targets - 1) * CulledSegmentVec4s * 16);
      expect(gpu.stats.bytes).toBe(bytes);
      // nor of the first with one the others don't have, whose number is above all of theirs
      const other = { ...parts[0], poses: { ...parts[0].poses, first: targets * copies } };
      const { created } = gpu.stats;
      const isLarger = copies * 2 * 36 < (targets - 1) * CulledSegmentVec4s * 16;
      expect(createObject(gpu).hold([parts[0], other])).toBe(!isLarger);
      if (isLarger) expect(gpu.stats).toMatchObject({ bytes, created });
    }
  });

  it('writes nothing anew for an object that holds the same again, its set of many more parts by now', () => {
    const gpu = createCompute({ hasMemory: false });
    const parts = createParts(new Array(1920).fill(3));
    const few = createObject(gpu);
    few.hold(parts.slice(0, 30));
    // each of twice as many as the one before
    for (let n = 60; n <= parts.length; n *= 2) createObject(gpu).hold(parts.slice(0, n));
    expect(getPoseSetStats(gpu.compute)).toMatchObject([{ holders: 7, parts: parts.length }]);
    const { created, copies } = gpu.stats;
    const { data } = few.holder;
    expect(few.hold(parts.slice(0, 30))).toBe(true);
    expect(gpu.stats).toMatchObject({ created, copies });
    expect(few.holder.data).toBe(data);
  });

  it('holds nothing where the rows are too many to bind with the slots, what others hold as it was', () => {
    const all = createParts([400, 200, 2]);
    const parts = all.slice(0, 2);
    // room for the rows of two objects
    const gpu = createCompute({ maxBytes: 604 * 36 + 2 * 256 + 100 });
    const [a, b, c] = [createObject(gpu), createObject(gpu), createObject(gpu)];
    expect([a, b, c].map((o) => o.hold(parts))).toEqual([true, true, false]);
    // nor with one more that fits
    expect(c.hold(all)).toBe(false);
    expect(getPoseSetStats(gpu.compute)).toMatchObject([{ holders: 2, parts: 2, used: 600 }]);
    for (const o of [a, b]) o.check();
    a.holder.release();
    expect(c.hold(parts)).toBe(true);
    for (const o of [b, c]) o.check();
  });
});
