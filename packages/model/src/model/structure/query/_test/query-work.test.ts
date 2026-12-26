/**
 * Copyright (c) 2026 Mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Task } from '@molstar/core/task';
import { describe, expect, it } from 'vitest';
import { Structure } from '../../structure.js';
import {
  isTooMuchTogether,
  type QueryTurns,
  QueryWork,
  QueryWorkMeter,
  queryMeterOf,
  queryWorkOf,
} from '../query-work.js';

const structureOf = () => Structure.create([]);
const Much = 30_000_000;

describe('the work of queries', () => {
  it('has a bound, higher for a larger structure', () => {
    const small = new QueryWork();
    small.spend(Much, 1000);
    expect(() => small.spend(Much, 1000)).toThrow(/^Together the queries here/);
    const large = new QueryWork();
    for (let i = 0; i < 10; i++) large.spend(Much, 200_000);
    expect(large.steps).toBe(10 * Much);
    try {
      small.spend(1, 1);
    } catch (e) {
      expect(isTooMuchTogether(`Error: ${(e as Error).message}`)).toBe(true);
    }
    expect(isTooMuchTogether('The query asks and compares too much')).toBe(false);
  });

  it('is of the plugin whose scene is being changed, and of that change', () => {
    const [one, other] = [new QueryWorkMeter(), new QueryWorkMeter()];
    const [mine, theirs] = [structureOf(), structureOf()];
    one.owns(mine);
    other.owns(theirs);
    expect(queryWorkOf(mine)).toBeUndefined();
    one.set(true);
    const work = queryWorkOf(mine)!;
    expect(work).toBeInstanceOf(QueryWork);
    expect([queryWorkOf(theirs), queryWorkOf(structureOf())]).toEqual([undefined, undefined]);
    one.set(false);
    expect(queryWorkOf(mine)).toBeUndefined();
    one.set(true);
    expect(queryWorkOf(mine)).not.toBe(work);
  });

  it('of one is not that of a light query, which is run after any', () => {
    const work = new QueryWork();
    expect(() => work.spend(3 * Much, 1000)).toThrow(/^Together/);
    work.spend(1000, 1000, true);
    expect(() => work.spend(1000, 1000)).toThrow(/^Together/);
  });

  it('of the frames of an animation is one a second, and comes back with the time between them', () => {
    const meter = new QueryWorkMeter();
    let time = 5000;
    const frames = (count: number, steps: number, free: number) =>
      Array.from({ length: count }, () => {
        meter.set(true, (time += free));
        meter.current!.spend(steps, 1000);
        meter.set(false);
        // (however long the page takes for them)
        return meter.frameShown((time += 700));
      });
    expect(frames(6, 3_000_000, 0)).toEqual([true, true, true, true, true, false]);
    meter.playing();
    expect(frames(1, 3_000_000, 0)).toEqual([true]);
    expect(frames(40, 3_000_000, 200).every(Boolean)).toBe(true);
  });

  describe('makes room for the page', () => {
    /** Some work in `count` parts, a turn due after each. */
    const work = (heard: number[], count = 3) =>
      function* (turns: QueryTurns | undefined) {
        for (let i = 0; i < count; i++) {
          heard.push(i);
          if (turns) turns.isDue = true;
          if (turns?.isDue) yield;
        }
        return heard.length;
      };
    /** As a plugin runs it: heard, so the page has its turns. */
    const inPage = <T>(task: T | Task<T>) => (task as Task<T>).run(() => {}, 50);
    const changing = () => {
      const meter = new QueryWorkMeter();
      meter.set(true);
      return meter;
    };

    it('only where a turn is due: else the answer is there at once', async () => {
      const meter = changing();
      expect(
        meter.run(function* () {
          return 5;
        }),
      ).toBe(5);
      const heard: number[] = [];
      const task = meter.run(work(heard));
      expect(Task.is(task)).toBe(true);
      expect(heard).toEqual([0]);
      let left = 9;
      const told: object[] = [];
      meter.left = () => left--;
      meter.told = (p) => told.push(p);
      expect(await inPage(task)).toBe(3);
      expect(told).toEqual([0, 1, 2].map((current) => ({ current, max: 9 })));
    });

    it('never within a frame, whose bound is the lower one', async () => {
      const meter = new QueryWorkMeter();
      await meter.asFrame(async () => {
        meter.set(true);
        expect(meter.run(work([]))).toBe(3);
        expect(() => meter.current!.spend(3 * Much, 10_000)).toThrow(/^Together/);
        meter.set(false);
      });
      meter.set(true);
      meter.current!.spend(3 * Much, 10_000);
      expect(Task.is(meter.run(work([])))).toBe(true);
    });

    it('in a change that waits behind a frame: only the frame has none', async () => {
      const meter = new QueryWorkMeter();
      let after: unknown;
      await meter.asFrame(async () => {
        meter.set(true);
        expect(meter.run(work([]))).toBe(3);
        meter.set(false);
        // (the state begins the next before whoever waits for the frame hears of its end)
        meter.set(true);
        after = meter.run(work([]));
      });
      expect(Task.is(after)).toBe(true);
    });

    it('not where nobody hears the task: then the bound is the lower one', async () => {
      const meter = changing();
      const task = meter.run(function* (turns) {
        turns!.isDue = true;
        yield;
        meter.current!.spend(3 * Much, 10_000);
      });
      await expect((task as Task<void>).run()).rejects.toThrow(/^Together/);
      expect(meter.run(work([]))).toBe(3);
      const beside = new QueryWorkMeter();
      let given: unknown = 'none';
      const asks = Task.create('Asks', (ctx) =>
        beside.runIn(ctx, function* (turns) {
          given = turns;
        }),
      );
      await asks.run();
      expect(given).toBeUndefined();
      await inPage(asks);
      expect(given).toBeDefined();
    });

    it('no more once it is disposed of: what is under way ends at its turn, and every query after', async () => {
      const meter = changing();
      const structure = structureOf();
      meter.owns(structure);
      const heard: number[] = [];
      const ended = inPage(meter.run(work(heard)));
      meter.dispose();
      await expect(ended).rejects.toMatchObject({ isAborted: true });
      expect(heard).toEqual([0]);
      meter.set(true);
      expect(meter.current).toBeUndefined();
      expect(() => meter.run(work(heard))).toThrow();
      await expect(
        inPage(Task.create('Asks', (ctx) => queryMeterOf(structure)!.runIn(ctx, work(heard)))),
      ).rejects.toMatchObject({ isAborted: true });
      expect(heard).toEqual([0]);
    });

    it('ends at a turn once it is stopped, and every query after; the next change is whole', async () => {
      const meter = changing();
      const stop = new AbortController();
      const end = meter.stopsBy(() => [stop.signal]);
      const heard: number[] = [];
      const task = meter.run(work(heard)) as Task<number>;
      stop.abort();
      await expect(task.run()).rejects.toMatchObject({ isAborted: true });
      expect(heard).toEqual([0]);
      expect(meter.isGivenUp).toBe(true);
      expect(() => meter.run(work(heard))).toThrow();
      end();
      meter.set(true);
      expect(meter.isGivenUp).toBe(false);
      expect(await inPage(meter.run(work(heard)))).toBe(4);
    });

    it('a query that gives none for too long ends', () => {
      const { turns } = changing().current!;
      turns!.isDue = true;
      turns!.tick(1000);
      expect(() => turns!.tick(6_000_000)).toThrow(/^The query asks and compares too much/);
    });
  });
});
