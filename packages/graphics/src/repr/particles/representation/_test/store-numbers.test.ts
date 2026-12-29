/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { Particle, type ParticleList } from '@molstar/model/model/particles/particle-list';
import { TargetMemberPool, TargetNumbers } from '../target/member-pool.js';
import { ParticlePageStore, StorePageSize, type StorePlacement } from '../target/page-store.js';
import { StoreNumbers } from '../target/store-numbers.js';

/** `n` particles of the targets `of`, one after another */
const createList = (n: number, ...of: number[]): ParticleList =>
  Particle.create({
    label: 'list',
    coordinates: new Float32Array(n * 3),
    targets: Int32Array.from({ length: n }, (_, i) => of[Math.floor((i / n) * of.length)]),
    targetMapping: new Map(of.map((t) => [t, { kind: 'shape' }])),
  } as never);

const Places = [0, 100_000, 200_000];
const placementOf = (centers: ReadonlyMap<number, Vec3>): StorePlacement => ({
  centerOf: (t) => centers.get(t)!,
  targets: centers,
});
const createCenters = (n = 8) => new Map(Array.from({ length: n }, (_, t) => [t, Vec3.create(t, 0, 0)]));

/** a store of `lists` at their places, its numbers found as a layer's are */
function createStore(lists: readonly ParticleList[], centers = createCenters()) {
  const pages = lists.map((list, i) => ({ start: Places[i], list }));
  const store = new ParticlePageStore({ numbers: StoreNumbers.forPages(pages, centers) });
  for (const { start, list } of pages) store.add(start, list, start, placementOf(centers));
  return store;
}
const contentsOf = (store: ParticlePageStore, key: number) =>
  Array.from(store.getBlock(key)!.pages, (p) => store.shared!.contents[p]);

describe("the numbers of a list's page stores", () => {
  const lists = () => [createList(StorePageSize * 2 + 5, 1, 2), createList(40, 3), createList(StorePageSize, 4, 1)];

  it('are the same for stores of the same pages, what each page is of too', () => {
    const of = lists();
    const [a, b] = [createStore(of), createStore(of)];
    expect(b.numbers).toBe(a.numbers);
    expect(a.numbers.pageCount).toBe(5);
    for (const key of Places) {
      expect([...b.getBlock(key)!.pages]).toEqual([...a.getBlock(key)!.pages]);
      expect(contentsOf(a, key).every((c) => !!c)).toBe(true);
      contentsOf(b, key).forEach((c, i) => expect(c).toBe(contentsOf(a, key)[i]));
    }
    for (const t of [1, 2, 3, 4]) expect(b.pool.get(t)).toBe(a.pool.get(t));
    // another list's: its own
    expect(createStore(lists()).numbers).not.toBe(a.numbers);
  });

  it('keep a place its pages while a store has it, for other particles there meanwhile', () => {
    const of = lists();
    const [a, b] = [createStore(of), createStore(of)];
    const { pages } = a.getBlock(0)!;
    const held = contentsOf(a, 0);
    const placement = placementOf(createCenters());
    // the first a version ahead: posed on
    const next = createList(StorePageSize * 2 + 5, 1, 2);
    a.remove(0);
    a.add(0, next, 0, placement);
    expect([...a.getBlock(0)!.pages]).toEqual([...pages]);
    expect(contentsOf(a, 0)).not.toContain(held[0]);
    expect(contentsOf(b, 0)[0]).toBe(held[0]);
    // the other after it
    b.remove(0);
    b.add(0, next, 0, placement);
    expect(contentsOf(b, 0)[0]).toBe(contentsOf(a, 0)[0]);
    // none there: the pages another's
    for (const s of [a, b]) s.remove(0);
    a.add(300_000, createList(StorePageSize, 5), 300_000, placement);
    expect([...pages]).toContain(a.getBlock(300_000)!.pages[0]);
  });

  it('tell pages of moved centers apart, not of another table of the same', () => {
    const of = lists();
    const centers = createCenters();
    const a = createStore(of, centers);
    const b = createStore(of, new Map(centers));
    expect(contentsOf(b, 0)[0]).toBe(contentsOf(a, 0)[0]);
    const moved = new Map(centers).set(2, Vec3.create(9, 9, 9));
    const c = createStore(of, moved);
    expect(c.numbers).toBe(a.numbers);
    expect(contentsOf(c, 0)[0]).not.toBe(contentsOf(a, 0)[0]);
    // without the target
    expect(contentsOf(c, Places[1])[0]).toBe(contentsOf(a, Places[1])[0]);
  });

  it('tell pages apart by whether a target is there, one missing in both tables asked for no center', () => {
    const of = lists();
    const centers = createCenters();
    const createWithout = (...missing: number[]) => {
      const targets = new Map([...centers].filter(([t]) => !missing.includes(t)));
      const store = new ParticlePageStore({
        numbers: StoreNumbers.forPages(
          of.map((list, i) => ({ start: Places[i], list })),
          targets,
        ),
      });
      const placement: StorePlacement = {
        targets,
        accepts: (t) => targets.has(t),
        centerOf(t) {
          if (!targets.has(t)) throw new Error(`no target ${t}`);
          return targets.get(t)!;
        },
      };
      of.forEach((list, k) => {
        store.add(Places[k], list, Places[k], placement);
      });
      return store;
    };
    const a = createWithout(2);
    expect(contentsOf(createWithout(2), 0)[0]).toBe(contentsOf(a, 0)[0]);
    expect(contentsOf(createWithout(), 0)[0]).not.toBe(contentsOf(a, 0)[0]);
  });

  it('has the members of a block once for the stores that leave out and scale the same targets', () => {
    const radii = new Float32Array(StorePageSize * 2 + 5).fill(2);
    const of = [{ ...createList(StorePageSize * 2 + 5, 1, 2), radii }, createList(40, 3)];
    const centers = createCenters();
    const create = (accepts: (t: number) => boolean, scaleByRadius: (t: number) => boolean) => {
      const pages = of.map((list, i) => ({ start: Places[i], list }));
      const store = new ParticlePageStore({ numbers: StoreNumbers.forPages(pages, centers) });
      const placement = { ...placementOf(centers), accepts, scaleByRadius };
      of.forEach((list, k) => {
        store.add(Places[k], list, Places[k], placement);
      });
      return store;
    };
    const membersOf = (store: ParticlePageStore, key: number) =>
      Array.from(store.getBlock(key)!.pages, (p) => store.members[p]);
    const [all, none] = [() => true, () => false];
    const a = create(all, none);
    const same = create((t) => t < 7, none);
    const without = create((t) => t !== 2, none);
    const scaled = create(all, (t) => t === 1);
    expect(new Set([a, same, without, scaled].map((s) => s.numbers)).size).toBe(1);
    membersOf(a, 0).forEach((m, i) => expect(membersOf(same, 0)[i]).toBe(m));
    for (const s of [without, scaled]) {
      expect(membersOf(s, 0)[0]).not.toBe(membersOf(a, 0)[0]);
      // target 3's: neither left out nor scaled
      expect(membersOf(s, Places[1])[0]).toBe(membersOf(a, Places[1])[0]);
    }
    // left out, its particles where they were; scaled, not
    expect(contentsOf(without, 0)[0]).toBe(contentsOf(a, 0)[0]);
    expect(contentsOf(scaled, 0)[0]).not.toBe(contentsOf(a, 0)[0]);
    expect(membersOf(scaled, 0)[0]!.maxScale).toBe(2);
    // each store its own count of them, the numbers held while one has them
    const m = a.pool.get(2);
    expect([a, same, without].map((s) => s.pool.counts[m] ?? 0)).toEqual([a.pool.counts[m], a.pool.counts[m], 0]);
    a.remove(0);
    expect(membersOf(create(all, none), 0)[0]).toBe(membersOf(same, 0)[0]);
    expect(same.pool.get(2)).toBe(m);
  });

  it('are its own for a store of other pages for the most, or once the others are gone', () => {
    const of = lists();
    const a = createStore(of);
    // one of three places the same, one page of four
    expect(createStore([createList(StorePageSize * 2 + 5, 1), of[1]]).numbers).not.toBe(a.numbers);
    // a few of its pages alone: its textures as large as the whole list's
    expect(createStore([createList(1, 1), of[1]]).numbers).not.toBe(a.numbers);
    a.dispose();
    expect(createStore(of).numbers).not.toBe(a.numbers);
  });
});

describe("the numbers of a list's targets", () => {
  it("are a target's while any store has it, another's once none has", () => {
    const numbers = new TargetNumbers();
    expect([numbers.acquire(7, 2), numbers.acquire(8, 2), numbers.acquire(7, 2)]).toEqual([0, 1, 0]);
    numbers.release(7);
    expect(numbers.get(7)).toBe(0);
    // no room and none free: one more
    expect(numbers.acquire(9, 2)).toBe(2);
    numbers.release(7);
    expect(numbers.get(7)).toBe(-1);
    // its own again on its return
    expect(numbers.getLast(7)).toBe(0);
    expect(numbers.acquire(7, 2)).toBe(0);
    numbers.release(7);
    expect(numbers.acquire(10, 2)).toBe(0);
    expect(numbers.getLast(7)).toBe(-1);
    expect(numbers.countWith([7, 8, 11])).toBe(5);
  });

  it("keep no center of a target replaced while another store's number for it was another", () => {
    const numbers = new TargetNumbers();
    const [a, b] = [new TargetMemberPool(numbers), new TargetMemberPool(numbers)];
    a.capacity = b.capacity = 2;
    let center = Vec3.create(1, 0, 0);
    const centerOf = (t: number) => (t === 7 ? center : Vec3());
    a.release(a.acquire(7, centerOf));
    // the other has it at the second number
    b.acquire(8, centerOf);
    b.release(b.acquire(9, centerOf));
    b.acquire(10, centerOf);
    b.release(b.get(8));
    expect(b.acquire(7, centerOf)).toBe(1);
    center = Vec3.create(5, 0, 0);
    for (const pool of [a, b]) pool.renew(7, centerOf);
    for (const t of [10, 7]) b.release(b.get(t));
    for (const t of [11, 12]) b.acquire(t, centerOf);
    for (const t of [11, 12]) b.release(b.get(t));
    const m = a.acquire(7, centerOf);
    expect([...a.centers.subarray(m * 3, m * 3 + 3)]).toEqual([5, 0, 0]);
  });

  it('are none past the room of the store that asks, where a free one within it is', () => {
    const numbers = new TargetNumbers();
    for (let t = 0; t < 6; ++t) numbers.acquire(t, 100);
    numbers.release(5);
    numbers.release(1);
    // the one it had past the room: the free one within it
    expect(numbers.acquire(5, 4)).toBe(1);
    expect(numbers.get(5)).toBe(1);
    numbers.release(5);
    expect(numbers.acquire(1, 4)).toBe(1);
  });
});
