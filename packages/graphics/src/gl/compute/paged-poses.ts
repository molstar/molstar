/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { CulledPagedFlag } from '../culled-data.js';
import { type ComputeContext, type StorageBuffer, StorageViewAlignment } from '../compute.js';
import { createRangeAllocator, type RangeAllocator } from '../range-allocator.js';
import type { PageMembers } from './page-members.js';

/**
 * The values, members and composed poses of page stores' pages (`paged-cull.ts`), held by what a page is of: the
 * cullers of a list's layers (`PagedCullSource.shared`) hold one copy of them, a culler of numbers of its own one alone.
 *
 * Two buffers: the values, a block a page's positions and rotations as stored and one its members (`PageMembers`: of
 * its own, a layer that leaves targets out has others), and the poses, a slot a particle (`PagedPoseWords`), a range a
 * page, after the holders' fronts (`CulledData`'s header and segments: a block a holder, read from its own on,
 * `ComputeContext.createBufferView`) and before the slots of a frame (a list's with templates, its culler alone).
 * A culler's tables say where its pages' values and poses are, so two versions of a page stand beside each other, each
 * read by the cullers that hold it. Why: they were a layer's each, two thirds of them the same words (the yeast cell's
 * three layers 3.3 GB)
 */

/**
 * u32s of a composed pose (a slot's): `t` and the scale (f32), the quaternion (two snorm16x2), its store index (its
 * page's first and its index), its member
 */
export const PagedPoseWords = 8;
const PoseBytes = PagedPoseWords * 4;
/** a range of none: past the device's buffer limit, or a page's that is not held */
export const NoSlots = 0xffffffff;
/**
 * the most a buffer of the cull is given past what it needs as it grows (`getPagedRoom`), 128 MB, as the sphere
 * raster's chunks (`getChunkRoom`)
 */
export const PagedSpareBytes = 128 * 1024 * 1024;
/**
 * The bytes a buffer of `held` bytes is given to hold `need`: half as many again as it had, at most `PagedSpareBytes`
 * more. Why at most: a list given whole is held with no room to spare, its next page took half of it again (the yeast
 * cell's poses 960 MB: 480 more)
 */
export function getPagedRoom(held: number, need: number) {
  return Math.max(need, held + Math.min(Math.ceil(held / 2), PagedSpareBytes));
}
/**
 * the fronts of a set of several holders given room for this many of the one asking, of the device's limit a share at
 * most (`FrontsShare`: a small one the poses'). Why: the poses are after them, a layer more would move all of them (a
 * front 0.5 MB of thousands of targets)
 */
const FrontsRoom = 4;
const FrontsShare = 1 / 64;

/** A range of a set's buffer, `size` units of it from `first` (`NoSlots`: none) */
interface PagedRange {
  readonly size: number;
  first: number;
}

/** What several cullers hold in the values' buffer, in words */
interface PagedBlock extends PagedRange {
  readonly key: unknown;
  holders: number;
}

/** A page's particles: their positions and rotations, and their poses (of none: a template's, a frame's) */
interface PagedParticles extends PagedBlock {
  readonly count: number;
  readonly slots: PagedRange;
  /** whether they are in the buffer (`write`) */
  written: boolean;
}

/** A page in a set, as a culler holds it */
export interface PagedPlace {
  readonly particles: PagedParticles;
  /** the words of its `PageMembers`, in the buffer once it has room */
  readonly members: PagedBlock;
}

/** What a page to be held is */
export interface PagedPage {
  /** what its particles are of */
  readonly key: unknown;
  readonly count: number;
  /** whether its particles have a pose each */
  readonly isPosed: boolean;
  readonly members: PageMembers;
}

export interface PagedPosesHost {
  /** the buffers are others, the poses begin elsewhere in them, or there is room for more */
  onMoved(): void;
  /** the only holder's pages lost their slots, or may be given some now: `hold` to be asked, of no other pages too */
  onPlaced(): void;
  /** the slots its frames need after the poses, `fit` at most */
  getFrameRoom(fit: number): number;
}

/** A culler's part in a set */
export interface PagedPoses {
  /** the buffers, as the kernels bind them */
  readonly poses: StorageBuffer;
  readonly values: StorageBuffer;
  /** the poses' buffer from its front on, as the draws read it (`CulledData`) */
  readonly data: StorageBuffer;
  /** the poses' first vec4 in `poses` */
  readonly base: number;
  /** the pages' slots there is room for, a frame's after them */
  readonly slots: number;
  readonly frameRoom: number;
  /** the slots the device's limit leaves a frame */
  readonly frameLimit: number;
  /** the bytes of the values' buffer in use */
  readonly valueBytes: number;
  /**
   * its front (its word 2, the poses' first vec4 from there, written here); `range`: the words that changed alone, of
   * a front of the same length. False where the device's limit has no room for it beside the pages held, others' too:
   * for a set of its own. Why: what others draw would lose its slots, and they may be between two versions of the list
   */
  setFront(front: Uint32Array, range?: readonly [number, number]): boolean;
  /**
   * `pages` held: those no holder has given slots, and a block to be written by who finds it not (`write`), room made
   * for them at once; `ahead`: room for as many bytes of values in all, those to come with them. None of them held
   * (undefined) where the device's limit has no room for them beside the pages others hold: for a set of its own
   */
  hold(pages: readonly PagedPage[], ahead?: number): PagedPlace[] | undefined;
  /** pages were left without room though others hold some: for a set of its own too */
  readonly isCrowded: boolean;
  release(place: PagedPlace): void;
  /** the particles of `place` written */
  write(place: PagedPlace, positions: ArrayBufferView, rotations: ArrayBufferView | undefined): void;
  /** the frame's slots as its host needs them now */
  sizeFrame(): void;
  /** its front let go (its pages released before); the last's set with it */
  destroy(): void;
}

/** the words of a particle's position and rotation */
export interface PagedValueFormat {
  readonly positionWords: number;
  readonly rotationWords: number;
}

/** per device, by whose numbers its pages have, the sets of each format */
const Sets = new WeakMap<ComputeContext, WeakMap<object, Map<string, PagedPoseSet>>>();

/** `host`'s part of the set of `numbers` (`PagedCullSource.shared`; none: a set of its own) */
export function openPagedPoses(
  compute: ComputeContext,
  host: PagedPosesHost,
  format: PagedValueFormat,
  numbers?: object,
): PagedPoses {
  if (!numbers) return createSet(compute, format, true, () => {}).open(host);
  let byNumbers = Sets.get(compute);
  if (!byNumbers) Sets.set(compute, (byNumbers = new WeakMap()));
  let sets = byNumbers.get(numbers);
  if (!sets) byNumbers.set(numbers, (sets = new Map()));
  const key = `${format.positionWords},${format.rotationWords}`;
  let set = sets.get(key);
  if (!set) sets.set(key, (set = createSet(compute, format, false, () => sets.delete(key))));
  return set.open(host);
}

/** what the sets of `numbers` hold on `compute`: for tests */
export function getPagedPosesStats(compute: ComputeContext, numbers: object) {
  return [...(Sets.get(compute)?.get(numbers)?.values() ?? [])].map((s) => s.stats);
}

interface Holder {
  readonly host: PagedPosesHost;
  front: Uint32Array | undefined;
  /** its front's block, in vec4s */
  block: number;
  size: number;
  data: StorageBuffer | undefined;
}

interface PagedPoseSet {
  open(host: PagedPosesHost): PagedPoses;
  readonly stats: {
    readonly holders: number;
    /** the pages' particles held */
    readonly places: number;
    /** the pages' members held */
    readonly members: number;
    readonly slots: number;
  };
}

function createSet(
  compute: ComputeContext,
  { positionWords, rotationWords }: PagedValueFormat,
  /** of one holder: its front of any size, the poses right after it */
  isOwn: boolean,
  onEmpty: () => void,
): PagedPoseSet {
  // a storage buffer's size a multiple of 4: of 16 (a vec4's) where that is within the device's binding limit, else of
  // 4 (the limit 2^31 - 4: rounded up to 16, 2^31, refused); a growth's room to spare capped at the limit by its caller
  const createBuffer = (bytes: number, label: string) => {
    const aligned = Math.ceil(bytes / 16) * 16;
    const size = aligned <= compute.maxStorageBufferSize ? aligned : Math.ceil(bytes / 4) * 4;
    return compute.createBuffer(Math.max(16, size), label);
  };
  let poses = createBuffer(16, 'paged cull poses');
  let values = createBuffer(16, 'paged cull values');
  const holders = new Set<Holder>();

  // the fronts, in vec4s: `base` of them before the poses
  let base = 0;
  const frontUnit = isOwn ? 1 : StorageViewAlignment / 16;
  const fronts = createRangeAllocator(0, frontUnit);

  const particles = new Map<unknown, PagedParticles>();
  const members = new Map<unknown, PagedBlock>();
  const slots = createRangeAllocator(0, 1);
  const words = createRangeAllocator(0, 1);
  let frameRoom = 0;
  /** what the device's limit leaves without slots or a block: tried again as others let go of theirs */
  const slotless = new Set<PagedRange>();
  const blockless = new Set<PagedBlock>();
  const maxWords = Math.floor(compute.maxStorageBufferSize / 4);

  /** the slots the device's limit holds after the fronts: the pages' and the frame's */
  const limitSlots = (of = base) => Math.floor((compute.maxStorageBufferSize - of * 16) / PoseBytes);
  // the pages' slots first, the frame's what they leave: one at least
  const maxSlots = (of = base) => Math.max(1, limitSlots(of) - 1);
  /** the pages' slots there may be beside the frame's as they are */
  const spareSlots = () => Math.min(maxSlots(), limitSlots() - frameRoom);
  const setFrameRoom = (capacity: number) => {
    const fit = Math.max(1, limitSlots() - capacity);
    frameRoom = 0;
    for (const h of holders) frameRoom = Math.max(frameRoom, h.host.getFrameRoom(fit));
  };

  function moved() {
    for (const h of [...holders]) h.host.onMoved();
  }
  function writeFront(h: Holder, range?: readonly [number, number]) {
    const { front } = h;
    if (!front || front.length === 0) return;
    if (front.length > 3 && front[3] === CulledPagedFlag) front[2] = base - h.block;
    if (range) poses.write(front.subarray(range[0], range[1]), h.block * 16 + range[0] * 4);
    else poses.write(front, h.block * 16);
  }

  /** room for `capacity` slots after `nextBase` vec4s of fronts, the frame's after them; what was there copied */
  function size(capacity: number, nextBase: number) {
    const from = base;
    base = nextBase;
    if (from !== base && slots.capacity > spareSlots()) {
      trim();
      capacity = slots.capacity;
    }
    setFrameRoom(capacity);
    // the frame's slots not kept: written each cull
    const bytes = base * 16 + (capacity + frameRoom) * PoseBytes;
    if (poses.byteLength < bytes || from !== base) {
      const kept = Math.min(slots.end, capacity) * PoseBytes;
      const next = createBuffer(Math.max(bytes, base * 16 + 16), 'paged cull poses');
      if (kept > 0) poses.copyTo(next, from * 16, base * 16, Math.min(kept, poses.byteLength - from * 16));
      poses.destroy();
      poses = next;
      // the copy before the fronts and the composes written after (a write goes ahead of the commands not submitted)
      compute.submit();
      for (const h of holders) {
        h.data = undefined;
        writeFront(h);
      }
    }
    slots.grow(capacity);
    moved();
    // the pages without slots tried again (some let go just now), though the store may not have changed
    if (from !== base && slotless.size > 0 && holders.size === 1) for (const h of holders) h.host.onPlaced();
  }
  /**
   * the slots past the device's limit let go, the pages that have some of them left with none (not drawn), and of the
   * room to spare what the frame's take
   */
  function trim() {
    const most = maxSlots();
    for (const p of particles.values()) {
      const s = p.slots;
      if (s.first === NoSlots || s.first + s.size <= most) continue;
      slots.free(s.first, s.size);
      s.first = NoSlots;
      slotless.add(s);
    }
    slots.shrink(spareSlots());
  }

  /**
   * `ranges` given free ones of `of`: those that found none. Why one as large as one before it that found none is not
   * tried: thousands waiting for room looked through every free range at each change
   */
  function take<R extends PagedRange>(of: RangeAllocator, ranges: readonly R[]) {
    const left: R[] = [];
    let least = Number.POSITIVE_INFINITY;
    for (const r of ranges) {
      if (r.size === 0) continue;
      const first = r.size < least ? of.allocate(r.size) : -1;
      if (first < 0) {
        least = Math.min(least, r.size);
        left.push(r);
      } else r.first = first;
    }
    return left;
  }
  /**
   * `ranges` given free ones of `of`, then room for all that found none made at once (`grow`): what they need, or with
   * room to spare where that is more (`getPagedRoom`: a few pages of a view's step), within the device's limit (what is
   * past it has none: its page not drawn), `ahead` units in all at least. Why: grown a page at a time a whole list's
   * buffer kept up to half its size as room nothing used, and was held twice as it was copied
   */
  function give<R extends PagedRange>(
    of: RangeAllocator,
    ranges: readonly R[],
    lacking: Set<R>,
    unitBytes: number,
    /** the units there may be, and with room to spare */
    most: number,
    spare: number,
    grow: (capacity: number) => void,
    ahead = 0,
  ) {
    // (`ranges` are among those ahead)
    const inAll = Math.min(most, of.used + ahead);
    let left = take(of, ranges);
    let need = left.length > 0 ? of.end : 0;
    // none made for what is past the limit: it took the frame's, and the page still had none
    for (const r of left) if (need + r.size <= most) need += r.size;
    need = Math.max(need, inAll);
    if (need > of.capacity) {
      const grown = Math.floor(getPagedRoom(of.capacity * unitBytes, need * unitBytes) / unitBytes);
      // the room to spare none of the frame's
      grow(Math.max(need, Math.min(grown, spare)));
      left = take(of, left);
    }
    for (const r of ranges) lacking.delete(r);
    for (const r of left) lacking.add(r);
  }
  const wordsOf = (page: PagedPage) => page.count * (positionWords + rotationWords);
  /** whether the device's limit has room for those of `pages` that no holder has */
  function hasRoom(pages: readonly PagedPage[]) {
    let usedSlots = slots.used;
    let usedWords = words.used;
    for (const page of pages) {
      if (!particles.has(page.key)) {
        if (page.isPosed) usedSlots += page.count;
        usedWords += wordsOf(page);
      }
      if (!members.has(page.members)) usedWords += page.members.words.length;
    }
    return usedSlots <= maxSlots() && usedWords <= maxWords;
  }
  /** room for `capacity` words of values, what was there copied */
  function sizeValues(capacity: number) {
    const next = createBuffer(capacity * 4, 'paged cull values');
    const kept = Math.min(words.end * 4, values.byteLength);
    if (words.used > 0 && kept > 0) {
      values.copyTo(next, 0, 0, kept);
      // before what is written after (a write goes ahead of the commands not submitted)
      compute.submit();
    }
    values.destroy();
    values = next;
    words.grow(capacity);
    moved();
  }
  function letGo(block: PagedBlock, held: Map<unknown, PagedBlock>) {
    block.holders -= 1;
    if (block.holders > 0) return false;
    held.delete(block.key);
    blockless.delete(block);
    if (block.first !== NoSlots) words.free(block.first, block.size);
    return true;
  }

  function open(host: PagedPosesHost): PagedPoses {
    const holder: Holder = { host, front: undefined, block: -1, size: 0, data: undefined };
    holders.add(holder);
    return {
      get poses() {
        return poses;
      },
      get values() {
        return values;
      },
      get data() {
        return (holder.data ??= holder.block > 0 ? compute.createBufferView(poses, holder.block * 16) : poses);
      },
      get base() {
        return base;
      },
      get slots() {
        return slots.capacity;
      },
      get frameRoom() {
        return frameRoom;
      },
      get frameLimit() {
        return Math.max(1, limitSlots() - slots.capacity);
      },
      get valueBytes() {
        return words.used * 4;
      },
      setFront(front, range) {
        const vec4s = Math.ceil(front.length / 4);
        const before = holder.front?.length;
        holder.front = front;
        if (holder.block >= 0 && (isOwn ? vec4s === holder.size : vec4s <= holder.size)) {
          writeFront(holder, front.length === before && range && range[1] > range[0] ? range : undefined);
          return true;
        }
        if (holder.block >= 0 && !isOwn) fronts.free(holder.block, holder.size);
        holder.size = vec4s;
        holder.block = isOwn ? 0 : fronts.allocate(vec4s);
        if (holder.block >= 0 && !isOwn) {
          writeFront(holder);
          holder.data = undefined;
          host.onMoved();
          return true;
        }
        if (!isOwn) {
          const spare = Math.floor((compute.maxStorageBufferSize / 16) * FrontsShare);
          const room = Math.max(vec4s, Math.min(vec4s * FrontsRoom, spare));
          const next = base + Math.ceil(room / frontUnit) * frontUnit;
          if (holders.size > 1 && slots.end > maxSlots(next)) return false;
          fronts.grow(next);
          holder.block = fronts.allocate(vec4s);
        }
        // the poses moved after the fronts (a copy), those the device's limit leaves no room for let go
        size(slots.capacity, isOwn ? vec4s : fronts.capacity);
        return true;
      },
      get isCrowded() {
        return holders.size > 1 && slotless.size + blockless.size > 0;
      },
      hold(pages, ahead = 0) {
        if (holders.size > 1 && !hasRoom(pages)) return undefined;
        // what is without room before last: a list posed on again and again keeps the same pages drawn at the device's
        // limit
        const lackSlots = [...slotless];
        const lackWords = [...blockless];
        const addedSlots: PagedRange[] = [];
        const addedWords: PagedBlock[] = [];
        const out: PagedPlace[] = [];
        for (const page of pages) {
          const { key, count } = page;
          let p = particles.get(key);
          if (!p) {
            const range = { size: page.isPosed ? count : 0, first: NoSlots };
            p = { key, count, size: wordsOf(page), first: NoSlots, slots: range, written: false, holders: 0 };
            particles.set(key, p);
            addedSlots.push(range);
            addedWords.push(p);
          }
          p.holders += 1;
          let m = members.get(page.members);
          if (!m) {
            m = { key: page.members, size: page.members.words.length, first: NoSlots, holders: 0 };
            members.set(page.members, m);
            addedWords.push(m);
          }
          m.holders += 1;
          out.push({ particles: p, members: m });
        }
        give(words, [...addedWords, ...lackWords], blockless, 4, maxWords, maxWords, sizeValues, ahead / 4);
        for (const m of [...addedWords, ...lackWords]) {
          if (m.first === NoSlots || members.get(m.key) !== m) continue;
          values.write((m.key as PageMembers).words, m.first * 4);
        }
        const toSlots = [...addedSlots, ...lackSlots];
        give(slots, toSlots, slotless, PoseBytes, maxSlots(), spareSlots(), (n) => size(n, base));
        return out;
      },
      release({ particles: p, members: m }) {
        letGo(m, members);
        if (!letGo(p, particles)) return;
        slotless.delete(p.slots);
        if (p.slots.first !== NoSlots) slots.free(p.slots.first, p.slots.size);
      },
      write({ particles: p }, positions, rotations) {
        if (p.first === NoSlots) return;
        const part = (v: ArrayBufferView, n: number) => new Uint8Array(v.buffer, v.byteOffset, p.count * n * 4);
        values.write(part(positions, positionWords), p.first * 4);
        if (rotationWords > 0 && rotations) {
          values.write(part(rotations, rotationWords), (p.first + p.count * positionWords) * 4);
        }
        p.written = true;
      },
      sizeFrame() {
        const last = frameRoom;
        setFrameRoom(slots.capacity);
        if (frameRoom !== last) size(slots.capacity, base);
      },
      destroy() {
        if (!holders.delete(holder)) return;
        if (holder.block >= 0 && !isOwn) fronts.free(holder.block, holder.size);
        if (holders.size > 0) return;
        poses.destroy();
        values.destroy();
        onEmpty();
      },
    };
  }
  return {
    open,
    get stats() {
      return { holders: holders.size, places: particles.size, members: members.size, slots: slots.used };
    },
  };
}
