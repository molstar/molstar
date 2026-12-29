/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { type ParticleList, type ParticleTarget, ParticleValues } from '@molstar/model/model/particles/particle-list';
import type { ParticlePage, ParticleSlots } from '@molstar/model/model/particles/particle-slots';
import { PagedCullPageSize, PagedMaxMembers } from '@molstar/graphics/gl/compute/paged-cull';
import { type BlockMembers, hasMembersOf } from './block-members.js';
import { TargetNumbers } from './member-pool.js';
import type { ParticlePageStore, StorePlacement } from './page-store.js';

/** A block's place in the numbers: its pages', whatever particles each store has there */
interface NumberedPlace {
  readonly pages: number[];
  /** the stores with a block there */
  stores: number;
  /**
   * per list held there (its particles from the place's first slot) what each of its pages is of, posed by a
   * placement (its targets' centers and scales)
   */
  readonly contents: WeakMap<ParticleList, { placement: StorePlacement; readonly pages: object[] }>;
  /** the members of the blocks the stores have there */
  readonly members: BlockMembers[];
}

/** whether the particles of `list` are posed the same by `a` and `b`: their targets' centers, their scales */
function arePosedAlike(list: ParticleList, a: StorePlacement, b: StorePlacement) {
  if (a === b) return true;
  // another table of targets a view's version, most often of the same: compared once each
  if (a.targets && a.targets === b.targets && !list.radii) return true;
  let last = NaN;
  let isSame = true;
  // (a target it has none for: its particles not drawn, no center to ask)
  const has = (p: StorePlacement, target: number) => !p.targets || p.targets.has(target);
  ParticleValues.forEachRun(list.targets, list.count, (_s, _e, target) => {
    if (!isSame || target === last) return;
    last = target;
    isSame = has(a, target)
      ? has(b, target) &&
        Vec3.exactEquals(a.centerOf(target), b.centerOf(target)) &&
        (!list.radii || !!a.scaleByRadius?.(target) === !!b.scaleByRadius?.(target))
      : !has(b, target);
  });
  return isSame;
}

/**
 * The numbers of the pages and members of page stores (`ParticlePageStore`): one for the stores of a list's layers
 * (`StoreNumbers.forPages`), so a composed pose, which names both, is the same in each, and the GPU holds it once
 * (`PagedCullSource.shared`). A block's pages are numbered by its place (its key), whatever stands there: a store a
 * version behind has the same numbers for other particles, told apart by what a page is of (`getContents`)
 */
export class StoreNumbers {
  readonly targets = new TargetNumbers();
  /** the pages there are (used and free) */
  pageCount = 0;
  /** the stores of these numbers */
  private stores = 0;
  private readonly places = new Map<number, NumberedPlace>();
  private readonly freePages: number[] = [];
  /** the pages of the lists given whole (`forPages`), and where each list seen is */
  private expected = 0;
  private readonly keys = new WeakMap<ParticleList, number>();

  /** @param isShared other stores may have them too */
  constructor(readonly isShared = false) {}

  open() {
    this.stores += 1;
  }
  close() {
    this.stores -= 1;
  }

  /** The numbers of the `count` pages of the block of `key`, those other stores have there first */
  acquirePages(key: number, count: number, list: ParticleList): readonly number[] {
    let place = this.places.get(key);
    if (!place) this.places.set(key, (place = { pages: [], stores: 0, contents: new WeakMap(), members: [] }));
    place.stores += 1;
    while (place.pages.length < count) place.pages.push(this.freePages.pop() ?? this.pageCount++);
    if (this.isShared) this.know(key, list);
    return place.pages;
  }

  releasePages(key: number) {
    const place = this.places.get(key);
    if (!place) return;
    place.stores -= 1;
    if (place.stores > 0) return;
    this.places.delete(key);
    for (const p of place.pages) this.freePages.push(p);
  }

  /** The members of `list` in the block of `key` by `placement`, where a store has them (`holdMembers`) */
  findMembers(key: number, list: ParticleList, placement: StorePlacement) {
    return this.places.get(key)?.members.find((m) => m.list === list && hasMembersOf(m, placement, this.targets));
  }

  /** a store's block of `key` (its pages acquired) of `members` */
  holdMembers(key: number, members: BlockMembers) {
    if (members.stores++ === 0) this.places.get(key)!.members.push(members);
  }

  /** `holdMembers`' let go, before the block's pages are */
  releaseMembers(key: number, members: BlockMembers) {
    if (--members.stores > 0) return;
    const held = this.places.get(key)!.members;
    held.splice(held.indexOf(members), 1);
  }

  /** What the pages of `list` in the block of `key` are of, by `placement`: an object a page for the stores there */
  getContents(key: number, list: ParticleList, placement: StorePlacement): readonly object[] {
    const { contents } = this.places.get(key)!;
    let known = contents.get(list);
    if (known && arePosedAlike(list, known.placement, placement)) known.placement = placement;
    else contents.set(list, (known = { placement, pages: [] }));
    for (let k = known.pages.length, n = Math.ceil(list.count / PagedCullPageSize); k < n; ++k) known.pages.push({});
    return known.pages;
  }

  private know(key: number, list: ParticleList) {
    this.keys.set(list, key);
    Owners.set(list, this);
  }

  /**
   * The numbers for a store of `pages` (a slot list's, `targets` its targets): those of a store that holds more than
   * half of them, itself not twice as large (a store's textures are by its numbers), else new ones; known by them from
   * now on. Why so soon: a list's layers are made side by side, their pages one after another
   */
  static forPages(pages: readonly ParticlePage[], targets: ReadonlyMap<number, unknown>): StoreNumbers {
    let count = 0;
    const held = new Map<StoreNumbers, number>();
    for (const { start, list } of pages) {
      const n = Math.ceil(list.count / PagedCullPageSize);
      count += n;
      const owner = Owners.get(list);
      if (owner && owner.stores > 0 && owner.keys.get(list) === start) held.set(owner, (held.get(owner) ?? 0) + n);
    }
    let numbers: StoreNumbers | undefined;
    let most = 0;
    for (const [n, of] of held) if (of > most) [numbers, most] = [n, of];
    if (!numbers || most * 2 <= Math.max(count, numbers.pageCount, numbers.expected) || !numbers.hasRoom(targets)) {
      numbers = new StoreNumbers(true);
    }
    numbers.expected = Math.max(numbers.expected, count);
    for (const { start, list } of pages) numbers.know(start, list);
    return numbers;
  }

  /** whether `targets` would all have a number a pose holds */
  private hasRoom(targets: ReadonlyMap<number, unknown>) {
    return this.targets.countWith(targets.keys()) <= PagedMaxMembers;
  }
}

/** the numbers a page's list was last given pages of */
const Owners = new WeakMap<ParticleList, StoreNumbers>();

/**
 * Whether the pages written into `store` by `changes` (`rewritten`: the retargeted ones too) hold more targets than its
 * objects' pools have room for (`capacity`): their objects then made again. A target's members let go are the removed
 * pages' alone (a page posed is let go one by one), so none is missed
 */
export function outgrowsPools(
  store: ParticlePageStore,
  capacity: number,
  changes: NonNullable<ReturnType<typeof ParticleSlots.getChanges>>,
  targets: ReadonlyMap<number, ParticleTarget>,
  accepts: (target: number) => boolean,
  rewritten: boolean,
) {
  // a member a target: never past it (a catalog's every target has room: `layoutPools`), those of the other layers
  // with them
  const numbers = store.numbers.targets;
  if (capacity === 0 || numbers.countWith(targets.keys()) <= capacity) return false;
  const written = [...changes.added, ...changes.posed, ...(rewritten ? changes.retargeted : [])];
  if (written.length === 0) return false;
  const { pool } = store;
  const counts = pool.counts.slice(0, pool.count);
  for (const p of changes.removed) {
    const members = store.getBlock(p.start)?.members;
    if (members) for (let i = 0; i < members.length; i += 2) counts[members[i]] -= members[i + 1];
  }
  // the numbers taken: its members', and those of other layers' stores alone
  let used = 0;
  for (let m = 0; m < Math.min(numbers.count, capacity); ++m) {
    const own = m < counts.length && pool.targets[m] >= 0;
    if (own && counts[m] > 0 ? true : numbers.getStores(m) > (own ? 1 : 0)) used += 1;
  }
  const asked = new Set<number>();
  for (const { list } of written) {
    ParticleValues.forEachRun(list.targets, list.count, (_s, _e, target) => {
      if (asked.has(target)) return;
      asked.add(target);
      const m = pool.get(target);
      if ((m >= 0 && counts[m] > 0) || !accepts(target)) return;
      const known = numbers.get(target);
      // another layer's member: its number counted, none of the room's where past it
      if (known >= 0 && numbers.getStores(known) > (m >= 0 ? 1 : 0)) used += known >= capacity ? capacity + 1 : 0;
      else used += 1;
    });
    if (used > capacity) return true;
  }
  return false;
}
