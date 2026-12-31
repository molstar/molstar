/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';

// The members of a slot list's store (`ParticlePageStore`): a target its member while it has
// instances (its geometry, levels and bounds once), a freed member's index a new target's. What the store's owner keeps
// per member (a pool of values, `target/slots.ts`) is by these indices. The indices are of numbers other stores may
// have too (a list's layers, `StoreNumbers`): a member there while any of them has it.

/** targets' ids under this: a member by a table, not a map */
const TableTargets = 1 << 22;

/** The numbers of targets: a target's own while a store has a member of it */
export class TargetNumbers {
  /** the numbers there are (used and free) */
  count = 0;
  /** per number the stores with a member of it */
  private stores = new Int32Array(64);
  /** per number the target that has it, or had it last */
  private targets = new Int32Array(64);
  /**
   * a target's number plus one (0 none) by target where its id is small, else a map: looked up a run (the yeast drawn
   * whole by its tiles: 2.29 M)
   */
  private table = new Int32Array(64);
  private readonly map = new Map<number, number>();
  /** the free numbers, the longest free first (a `Set` keeps the order they were added in) */
  private readonly free = new Set<number>();
  /** a free number by the target it had: given to that target again before any other (its values that target's) */
  private readonly dormant = new Map<number, number>();
  /** a free number's last target */
  private readonly lastTargets = new Map<number, number>();

  /** `target`'s number while a store has a member of it, else -1 */
  get(target: number): number {
    if (target >= 0 && target < TableTargets) return target < this.table.length ? this.table[target] - 1 : -1;
    return this.map.get(target) ?? -1;
  }

  /** `target`'s number, or the free one it had last, else -1 */
  getLast(target: number): number {
    const m = this.get(target);
    return m >= 0 ? m : (this.dormant.get(target) ?? -1);
  }

  /** the target of number `m`, one some store has a member of */
  getTarget(m: number) {
    return this.targets[m];
  }

  /** the stores with a member of number `m` */
  getStores(m: number) {
    return m < this.count ? this.stores[m] : 0;
  }

  /** the numbers there would be with all of `targets` */
  countWith(targets: Iterable<number>) {
    let count = this.count;
    for (const t of targets) if (this.getLast(t) < 0) count += 1;
    return count;
  }

  private set(target: number, m: number) {
    if (target >= 0 && target < TableTargets) {
      if (target >= this.table.length) {
        const table = new Int32Array(Math.min(TableTargets, Math.max(target + 1, this.table.length * 2)));
        table.set(this.table);
        this.table = table;
      }
      this.table[target] = m + 1;
    } else this.map.set(target, m);
  }

  /**
   * `target`'s number for a store with room for `capacity` members: the one it has in another, or had last where free,
   * else one never used while there is room, else the longest free one within it, else one more
   */
  acquire(target: number, capacity: number): number {
    let m = this.get(target);
    if (m >= 0) {
      this.stores[m] += 1;
      return m;
    }
    m = this.dormant.get(target) ?? -1;
    if (m >= capacity) m = -1;
    if (m < 0 && this.count >= capacity) {
      for (const f of this.free) {
        if (f >= capacity) continue;
        m = f;
        break;
      }
    }
    if (m >= 0) {
      this.free.delete(m);
      this.dormant.delete(this.lastTargets.get(m)!);
      this.lastTargets.delete(m);
    } else {
      m = this.count++;
      if (m >= this.stores.length) {
        const stores = new Int32Array(this.stores.length * 2);
        stores.set(this.stores);
        this.stores = stores;
        const targets = new Int32Array(stores.length);
        targets.set(this.targets);
        this.targets = targets;
      }
    }
    this.stores[m] = 1;
    this.targets[m] = target;
    this.set(target, m);
    return m;
  }

  /** a store's member of `target` freed: its number free with the last, kept for its return */
  release(target: number) {
    const m = this.get(target);
    this.stores[m] -= 1;
    if (this.stores[m] > 0) return;
    if (target >= 0 && target < TableTargets) this.table[target] = 0;
    else this.map.delete(target);
    // the number it had before (past a store's room then) another's
    const last = this.dormant.get(target);
    if (last !== undefined) this.lastTargets.delete(last);
    this.free.add(m);
    this.dormant.set(target, m);
    this.lastTargets.set(m, target);
  }
}

/** A target's member and its instances, by member index */
export class TargetMemberPool {
  /** a member's target, -1 a free member */
  targets = new Int32Array(64).fill(-1);
  /** a member's instances */
  counts = new Int32Array(64);
  /** per member its target's center (three a member) as a placement first gave it (`acquire`) */
  centers = new Float64Array(64 * 3);
  /** the members there are (used and free, or another store's) */
  count = 0;
  /**
   * the members its owner holds room for (a pool): a target new to the store takes a member never used while there is
   * room, a free one's (of another target, the longest free) where there is none, one more past it where none is free
   */
  capacity = Infinity;

  /**
   * @param numbers the targets' numbers, other stores' too
   * @param onGrow the members' arrays grew to `size`: the owner's per-member arrays grown alike
   * @param onAssign member `m` given to a target (its count 0): the owner's per-member values reset
   */
  constructor(
    private readonly numbers = new TargetNumbers(),
    private readonly onGrow?: (size: number) => void,
    private readonly onAssign?: (m: number) => void,
  ) {}

  /** `target`'s member, -1 where it has none */
  get(target: number) {
    const m = this.numbers.get(target);
    return m >= 0 && m < this.count && this.targets[m] === target ? m : -1;
  }

  /** `target`'s member, given one where it has none (its center `centerOf`'s: asked once a member, not a particle's run) */
  acquire(target: number, centerOf: (target: number) => Vec3) {
    let m = this.get(target);
    if (m >= 0) return m;
    m = this.numbers.acquire(target, this.capacity);
    if (m >= this.count) this.count = m + 1;
    if (m >= this.targets.length) this.grow(Math.max(m + 1, this.targets.length * 2));
    this.targets[m] = target;
    this.counts[m] = 0;
    const c = centerOf(target);
    this.centers[m * 3] = c[0];
    this.centers[m * 3 + 1] = c[1];
    this.centers[m * 3 + 2] = c[2];
    this.onAssign?.(m);
    return m;
  }

  /**
   * `target` given another (its member's values replaced in place): its member's center `centerOf`'s. Whether that moved
   * (the poses composed with it then stale)
   */
  renew(target: number, centerOf: (target: number) => Vec3) {
    const m = this.get(target);
    if (m < 0) return false;
    const c = centerOf(target);
    const o = m * 3;
    const centers = this.centers;
    if (centers[o] === c[0] && centers[o + 1] === c[1] && centers[o + 2] === c[2]) return false;
    centers[o] = c[0];
    centers[o + 1] = c[1];
    centers[o + 2] = c[2];
    return true;
  }

  /** Member `m` freed (its instances none): kept for its target's return, given to another where the pool is full */
  release(m: number) {
    this.numbers.release(this.targets[m]);
    this.targets[m] = -1;
  }

  /** every member freed: the store let go */
  dispose() {
    for (let m = 0; m < this.count; ++m) if (this.targets[m] >= 0) this.release(m);
  }

  private grow(size: number) {
    const targets = new Int32Array(size).fill(-1);
    targets.set(this.targets);
    this.targets = targets;
    const counts = new Int32Array(size);
    counts.set(this.counts);
    this.counts = counts;
    const centers = new Float64Array(size * 3);
    centers.set(this.centers);
    this.centers = centers;
    this.onGrow?.(size);
  }
}
