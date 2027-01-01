/**
 * Copyright (c) 2026-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it, vi } from 'vitest';
import {
  createLevelsOnDemand,
  type LevelValues,
  type LevelsOnDemandHost,
  type LevelsOnDemandKind,
  LevelsOnDemandTimes,
} from '../levels-on-demand.js';

type Geometry = { range: boolean; before: boolean; bytes: number; partial?: boolean; empty?: boolean };

/** items in three levels (two finer ones before the coarsest), their geometries made by the host as the levels hold them */
function create(memory = 0, finest?: (item: number) => number, updateMs = 0) {
  const levels: Map<number, Geometry>[] = [new Map(), new Map(), new Map()];
  for (const item of [1, 2, 3]) levels[2].set(item, { range: true, before: true, bytes: 0 });
  const updates: number[][] = [];
  /** what the host makes of an item at a level (`item * 10 + level`): with parts missing, or nothing */
  const made = new Map<number, Pick<Geometry, 'partial' | 'empty'>>();
  /** the host's next update throws (a make failed) */
  const fail = { next: false };
  const kind: LevelsOnDemandKind = {
    setDrawn(values, range, before) {
      const g = values as unknown as Geometry;
      const changed = g.range !== range || g.before !== before;
      g.range = range;
      g.before = before;
      return changed;
    },
    getToken: (values) => values,
    whenReady: () => undefined,
    isWhole: (values) => !(values as unknown as Geometry).partial,
    isEmpty: (values) => !!(values as unknown as Geometry).empty,
    getBytes: (values) => (values as unknown as Geometry).bytes,
  };
  let told = 0;
  let retold = 0;
  let turns: Promise<void> = Promise.resolve();
  const host: LevelsOnDemandHost = {
    coarsest: () => 2,
    getValues: (level, item) => levels[level].get(item) as unknown as LevelValues | undefined,
    getCost: () => 1,
    getMemory: () => memory,
    getFinest: finest,
    async update(changed, added) {
      updates.push(added.map((a) => a.item * 10 + a.level));
      if (updateMs > 0) await new Promise((resolve) => setTimeout(resolve, updateMs));
      if (fail.next) {
        fail.next = false;
        throw new Error('make failed');
      }
      for (const j of changed) {
        const held = new Set(onDemand.getHeld(j));
        for (const item of [...levels[j].keys()]) if (!held.has(item)) levels[j].delete(item);
        for (const item of held) {
          if (levels[j].has(item)) continue;
          levels[j].set(item, { range: false, before: false, bytes: 1024 * 1024, ...made.get(item * 10 + j) });
        }
      }
      return true;
    },
    written: () => {},
    told: () => {
      told += 1;
    },
    retell: () => {
      retold += 1;
    },
    run: (turn) => {
      turns = turn(undefined as never);
      return turns;
    },
    isLive: () => true,
  };
  const onDemand = createLevelsOnDemand(kind, host);
  onDemand.setCount(2);
  /** the turn a tell set off, run */
  const settle = async () => {
    await vi.advanceTimersByTimeAsync(1);
    await turns;
  };
  return { onDemand, levels, updates, settle, fail, made, told: () => told, retold: () => retold };
}

describe('levels of detail made as a view draws them', () => {
  it('makes the levels a view draws an item at, the coarser ones first, and draws the finest that is made', async () => {
    vi.useFakeTimers();
    const { onDemand, levels, updates, settle } = create();
    // item 1 at the finest level, 2 at the middle one, 3 at the coarsest
    onDemand.tell([1, 2, 3], [0, 1, 2], [10, 20, 30]);
    await settle();
    // nearest first, an item's coarser level before its finer one
    expect(updates[0]).toEqual([11, 10, 21]);
    expect([...onDemand.getHeld(0)]).toEqual([1]);
    expect([...onDemand.getHeld(1)].sort()).toEqual([1, 2]);
    // one level over the range before it: the finest made; the coarser ones over their ranges alone
    expect(levels[0].get(1)).toMatchObject({ range: true, before: true });
    expect(levels[1].get(1)).toMatchObject({ range: true, before: false });
    expect(levels[2].get(1)).toMatchObject({ range: true, before: false });
    expect(levels[1].get(2)).toMatchObject({ range: true, before: true });
    expect(levels[2].get(3)).toMatchObject({ range: true, before: true });
    onDemand.dispose();
  });

  it('makes every item at the finest level and lets none go till released (holdFinest)', async () => {
    vi.useFakeTimers();
    const { onDemand, settle, retold } = create();
    const release = onDemand.holdFinest([1, 2, 3]);
    let settled = false;
    void Promise.resolve(onDemand.whenSettled()).then(() => {
      settled = true;
    });
    for (let k = 0; k < 6; ++k) await settle();
    expect([...onDemand.getHeld(0)].sort()).toEqual([1, 2, 3]);
    expect(settled).toBe(true);
    // a view that draws none of them fine, a while on
    await vi.advanceTimersByTimeAsync(5000);
    onDemand.tell([1, 2, 3], [2, 2, 2], [10, 20, 30]);
    await settle();
    expect([...onDemand.getHeld(0)].sort()).toEqual([1, 2, 3]);
    const before = retold();
    release();
    await vi.advanceTimersByTimeAsync(5000);
    expect(retold()).toBe(before + 1);
    onDemand.dispose();
  });

  it('tells whether an item has a level to come: wanted, or made and not read (isMaking)', async () => {
    vi.useFakeTimers();
    const { onDemand, updates, made, settle } = create();
    // the middle level of 2 with parts missing: its finest, a turn later, is not made over it
    made.set(21, { partial: true });
    expect([1, 2, 3].map(onDemand.isMaking)).toEqual([false, false, false]);
    onDemand.tell([1, 3, 2], [1, 0, 0], [10, 20, 30]);
    expect([1, 2, 3].map(onDemand.isMaking)).toEqual([true, true, true]);
    await settle();
    await settle();
    expect(updates).toEqual([[11, 31, 30, 21]]);
    expect([1, 2, 3].map(onDemand.isMaking)).toEqual([false, false, false]);
    onDemand.dispose();
  });

  it('lets go of every level and wants nothing told before (letGoAll), till a view tells again', async () => {
    vi.useFakeTimers();
    const { onDemand, levels, updates, settle } = create();
    onDemand.tell([1, 2], [0, 1], [10, 20]);
    await settle();
    expect([...onDemand.getHeld(0)]).toEqual([1]);
    // wanted, not made yet
    onDemand.tell([3], [0], [30]);
    onDemand.letGoAll();
    let settled = false;
    onDemand.whenSettled()!.then(() => {
      settled = true;
    });
    await settle();
    expect(settled).toBe(true);
    expect(updates.at(-1)).toEqual([]);
    for (const j of [0, 1]) {
      expect([...onDemand.getHeld(j)]).toEqual([]);
      expect(levels[j].size).toBe(0);
    }
    for (const item of [1, 2, 3]) expect(levels[2].get(item)).toMatchObject({ range: true, before: true });
    onDemand.tell([1], [1], [10]);
    await settle();
    expect(updates.at(-1)).toEqual([11]);
    onDemand.dispose();
  });

  it('lets go of every level after the turn that runs (letGoAll)', async () => {
    vi.useFakeTimers();
    const { onDemand, settle } = create(0, undefined, 50);
    onDemand.tell([1], [0], [10]);
    await vi.advanceTimersByTimeAsync(10);
    onDemand.letGoAll();
    expect(onDemand.whenSettled()).toBeDefined();
    await vi.advanceTimersByTimeAsync(200);
    await settle();
    expect([...onDemand.getHeld(0), ...onDemand.getHeld(1)]).toEqual([]);
    expect(onDemand.whenSettled()).toBeUndefined();
    onDemand.dispose();
  });

  it('settles once what a view wants is made, over its turns (whenSettled), and at once with nothing wanted or held', async () => {
    vi.useFakeTimers();
    const { onDemand, updates, settle } = create();
    expect(onDemand.whenSettled()).toBeUndefined();
    // six levels to make, four a turn: two turns
    onDemand.tell([1, 2, 3], [0, 0, 0], [10, 20, 30]);
    let settled = false;
    onDemand.whenSettled()!.then(() => {
      settled = true;
    });
    await Promise.resolve();
    expect(settled).toBe(false);
    await settle();
    await settle();
    expect(updates.length).toBe(2);
    expect(settled).toBe(true);
    expect(onDemand.whenSettled()).toBeUndefined();
    // held: nothing made, so nothing to wait for
    onDemand.tell([1, 2, 3], [0, 0, 0], [10, 20, 30]);
    onDemand.setHeld(true);
    onDemand.tell([4], [0], [10]);
    expect(onDemand.whenSettled()).toBeUndefined();
    onDemand.dispose();
  });

  it('asks again for a level whose make failed, not holding it meanwhile', async () => {
    vi.useFakeTimers();
    const { onDemand, levels, updates, settle, fail } = create();
    fail.next = true;
    onDemand.tell([1], [1], [10]);
    await settle();
    expect(updates).toEqual([[11]]);
    // not held: the coarsest draws it, a view that wants it again has it made
    expect([...onDemand.getHeld(1)]).toEqual([]);
    expect(levels[2].get(1)).toMatchObject({ range: true, before: true });
    onDemand.tell([1], [1], [10]);
    await settle();
    expect(updates).toEqual([[11], [11]]);
    expect([...onDemand.getHeld(1)]).toEqual([1]);
    expect(levels[1].get(1)).toMatchObject({ range: true, before: true });
    onDemand.dispose();
  });

  it('makes an item no finer than its finest level', async () => {
    vi.useFakeTimers();
    const { onDemand, settle } = create(0, (item) => (item === 1 ? 1 : 2));
    onDemand.tell([1, 2], [0, 0], [10, 20]);
    await settle();
    await settle();
    expect([...onDemand.getHeld(0)]).toEqual([]);
    expect([...onDemand.getHeld(1)]).toEqual([1]);
    onDemand.dispose();
  });

  it('lets the finer levels no view drew for a while go over the memory to keep, the finest first', async () => {
    vi.useFakeTimers();
    const { onDemand, levels, settle } = create(1.5);
    onDemand.tell([1], [0], [10]);
    await settle();
    await settle();
    expect(levels[0].has(1) && levels[1].has(1)).toBe(true);
    // two MiB held of 1.5 to keep, the view elsewhere for a while: the finest level let go, the next drawn before it
    await vi.advanceTimersByTimeAsync(1500);
    onDemand.tell([1], [2], [1000]);
    await settle();
    expect(levels[0].has(1)).toBe(false);
    expect(levels[1].get(1)).toMatchObject({ range: true, before: true });
    onDemand.dispose();
  });

  it('makes and lets go nothing while held, draws what is made, and has the view told again on release', async () => {
    vi.useFakeTimers();
    const { onDemand, levels, updates, settle, retold } = create(1);
    onDemand.tell([1], [1], [10]);
    await settle();
    expect(updates.length).toBe(1);
    expect([...onDemand.getHeld(1)]).toEqual([1]);

    onDemand.setHeld(true);
    // wanted finer, and another item: nothing made
    onDemand.tell([1, 2], [0, 0], [5, 6]);
    await settle();
    expect(updates.length).toBe(1);
    expect([...onDemand.getHeld(0)]).toEqual([]);
    // the level made draws on
    expect(levels[1].get(1)).toMatchObject({ range: true, before: true });
    // over the memory and not drawn for long: not let go either
    await vi.advanceTimersByTimeAsync(5000);
    onDemand.tell([3], [2], [50]);
    await settle();
    expect([...onDemand.getHeld(1)]).toEqual([1]);
    expect(retold()).toBe(0);

    onDemand.setHeld(false);
    expect(retold()).toBe(1);
    // the view told again: made as it wants
    onDemand.tell([1, 2], [0, 0], [5, 6]);
    await settle();
    expect(updates.length).toBe(2);
    onDemand.dispose();
  });

  it('keeps what a still view draws over the memory to keep, and makes the rest of it', async () => {
    vi.useFakeTimers();
    const { onDemand, levels, updates, settle, retold } = create(1.5);
    // three items at the finest level: six geometries of a MiB each wanted, a turn makes four
    onDemand.tell([1, 2, 3], [0, 0, 0], [10, 20, 30]);
    await settle();
    expect(updates[0]).toEqual([11, 10, 21, 20]);
    // over the memory with the view's own: none of them let go however long the view stands (it tells once), the
    // farthest item's made too, and no turn after that
    for (let k = 0; k < 5; ++k) {
      await vi.advanceTimersByTimeAsync(1500);
      await settle();
    }
    expect(updates).toEqual([
      [11, 10, 21, 20],
      [31, 30],
    ]);
    for (const item of [1, 2, 3]) expect(levels[0].has(item) && levels[1].has(item)).toBe(true);
    // nothing the view left: it is not told again either
    expect(retold()).toBe(0);
    onDemand.dispose();
  });

  it('does not make what the view wanted on the way to where it is', async () => {
    vi.useFakeTimers();
    // an update of a second and a half: the view moves on while a turn's levels are made
    const { onDemand, updates, settle } = create(0, undefined, 1500);
    onDemand.tell([1, 2, 3], [0, 0, 0], [10, 20, 30]);
    await vi.advanceTimersByTimeAsync(1);
    expect(updates[0]).toEqual([11, 10, 21, 20]);
    // items 1 and 2 alone in view since, item 3 (still to be made) left behind
    await vi.advanceTimersByTimeAsync(1200);
    onDemand.tell([1, 2], [0, 0], [10, 20]);
    await vi.advanceTimersByTimeAsync(2000);
    await settle();
    expect(updates.length).toBe(1);
    expect([...onDemand.getHeld(1)].sort()).toEqual([1, 2]);
    onDemand.dispose();
  });

  it('forgets an item: no level holds it, and a view that draws it has it made anew', async () => {
    vi.useFakeTimers();
    const { onDemand, updates, settle } = create();
    onDemand.tell([1], [0], [10]);
    await settle();
    expect([...onDemand.getHeld(0)]).toEqual([1]);
    // told again as held: nothing to make
    onDemand.tell([1], [0], [10]);
    await settle();
    expect(updates.length).toBe(1);

    onDemand.forget(1);
    expect([...onDemand.getHeld(0)]).toEqual([]);
    expect([...onDemand.getHeld(1)]).toEqual([]);
    onDemand.tell([1], [0], [10]);
    await settle();
    expect(updates.length).toBe(2);
    expect(updates[1]).toEqual([11, 10]);
    onDemand.dispose();
  });

  it('draws a coarser level for one with parts missing, makes none finer over it, and makes it again later', async () => {
    vi.useFakeTimers();
    const { onDemand, levels, updates, settle, made } = create();
    made.set(11, { partial: true });
    onDemand.tell([1], [1], [10]);
    await settle();
    expect(updates).toEqual([[11]]);
    expect(levels[1].get(1)).toMatchObject({ range: false, before: false });
    expect(levels[2].get(1)).toMatchObject({ range: true, before: true });
    // nearer: nothing finer made over it
    onDemand.tell([1], [0], [5]);
    await settle();
    expect(updates).toEqual([[11]]);
    expect(onDemand.whenSettled()).toBeUndefined();
    // a while later there is room for it: let go, then made again, the finer one with it
    made.clear();
    await vi.advanceTimersByTimeAsync(LevelsOnDemandTimes.retryMs);
    onDemand.tell([1], [0], [5]);
    await settle();
    await settle();
    expect(updates).toEqual([[11], [], [11, 10]]);
    expect(levels[0].get(1)).toMatchObject({ range: true, before: true });
    expect(levels[1].get(1)).toMatchObject({ range: true, before: false });
    onDemand.dispose();
  });

  it('makes a level that never fits again ever more seldom, and not for a still view', async () => {
    vi.useFakeTimers();
    const { onDemand, levels, updates, settle, made } = create();
    made.set(11, { partial: true });
    // a view moving for a minute, told each 100 ms
    for (let k = 0; k < 600; ++k) {
      onDemand.tell([1], [0], [10]);
      await settle();
      await vi.advanceTimersByTimeAsync(99);
    }
    const tries = updates.filter((added) => added.includes(11)).length;
    expect(tries).toBeGreaterThan(3);
    expect(tries).toBeLessThan(8);
    expect(levels[2].get(1)).toMatchObject({ range: true, before: true });
    const { length } = updates;
    await vi.advanceTimersByTimeAsync(1000 * 1000);
    expect(updates.length).toBe(length);
    onDemand.dispose();
  });

  it('draws a coarser level for one without any geometry, but where none coarser has any', async () => {
    vi.useFakeTimers();
    const { onDemand, levels, updates, settle, made } = create();
    made.set(11, { empty: true });
    onDemand.tell([1], [1], [10]);
    await settle();
    expect(levels[2].get(1)).toMatchObject({ range: true, before: true });
    // as it is made: not made again, nor a finer one it is not drawn with
    await vi.advanceTimersByTimeAsync(10 * 1000);
    onDemand.tell([1], [0], [5]);
    await settle();
    expect(updates).toEqual([[11]]);
    // the coarsest empty too: the finest drawn
    levels[2].get(2)!.empty = true;
    made.set(21, { empty: true });
    onDemand.tell([2], [1], [10]);
    await settle();
    onDemand.tell([2], [0], [5]);
    await settle();
    expect(levels[0].get(2)).toMatchObject({ range: true, before: true });
    onDemand.dispose();
  });
});
