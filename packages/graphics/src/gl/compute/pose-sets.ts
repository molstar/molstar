/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { InstancePoses } from '@molstar/core/math/geometry/instance-transforms';
import { GridPositions } from '@molstar/core/math/geometry/grid-positions';
import { Mat4 } from '@molstar/core/math/linear-algebra/3d/mat4';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { type ComputeContext, type ComputeKernel, type StorageBuffer, StorageViewAlignment } from '../compute.js';
import { type CulledPoseSlots, CulledSegmentVec4s, CulledSlotsFlag, floatBits } from '../culled-data.js';
import { createRangeAllocator, type RangeAllocator } from '../range-allocator.js';
import type { CulledPoseExpander } from './culled-poses.js';
import { ScratchIdleMs } from './scratch.js';
import { SharedCellBits } from './cell-cull.js';
import { isGridAlike, type SceneGrid } from './scene-cells.js';
import type { U32RunWriter } from './u32-runs.js';

/**
 * The poses of a context's culled objects read by slot (`CulledData`, `CulledSlotsFlag`), held once by those that place the
 * same: the layers of a list (its surfaces near, its spheres farther: an object a kind at least) are of the same
 * targets, 36 B a copy each (the yeast cell's 31 M: 1 GB a layer). A set is one buffer, a stage's bindings are few:
 * - its objects' blocks, each read from its own on (`ComputeContext.createBufferView`): the header, and the rows of the
 *   object's segments (their groups and levels are its own)
 * - per slot the number of its part: the row its segment has in the block of each object
 * - per slot its pose
 * A part is a segment's instances, the same as another's where its arrays, what their values are of (`InstancePoses.source`),
 * its range of them, center, scale and matrix are. Its number stays while an object holds it, and its slots whatever the
 * others take: what they culled holds, also what a canvas recorded into a frame still open as another's objects change.
 * Only a set made smaller moves them (`PoseHolderHost.onMove`), by a timer: between frames
 */
export interface PoseHolder {
  /** the data the object reads (`CulledData`), while it holds parts */
  readonly data: StorageBuffer;
  /** per part held (`hold`) the number of its row and its first slot */
  readonly numbers: Uint32Array;
  readonly firsts: Uint32Array;
  /** the rows its numbers reach */
  readonly rowCount: number;
  /**
   * Holds `parts` in place of those before: found in a set, or added to one, their numbers and poses written on the GPU
   * and submitted. Its rows are the caller's to write then (`CulledSegmentVec4s` each, by number from the data's vec4 1
   * on). False, nothing held, where there are none or too many for a buffer to bind, and where data of its own takes less
   * than its rows would (a few of a set's many parts, their numbers high)
   */
  hold(parts: readonly CulledPoseSlots[]): boolean;
  /** the particles of the list its poses are of */
  readonly particles: number;
  /**
   * Per slot the scene cell of its instance, held once by the objects of the set: in the cells of its grid where that is
   * like `grid` (`isGridAlike`), else in new ones of `grid`. Returns the grid, the bit of the words that is the
   * caller's (`InstanceCopySchema.uDrawnBit`), and per part held whether its cells are there already; the others the
   * caller's to write now. Why those are read, not made again: a layer's spheres may have centers of their own, an
   * instance's cell is where the first put it for all. Those the caller itself wrote in commands not submitted yet are its
   * to write again: what a build reads is written ahead of them, so they run by what it has now. None (undefined) where all bits are others', or the cells more
   * than a word's bits below hold
   */
  holdCells(
    grid: SceneGrid,
  ): { readonly grid: SceneGrid; readonly bit: number; readonly placed: readonly boolean[] } | undefined;
  /** the buffer of the cells held, another once the set grew (`PoseHolderHost.onMove`); none where they were let go */
  readonly cells: StorageBuffer | undefined;
  releaseCells(): void;
  /** Holds nothing: what no other object holds is let go */
  release(): void;
}

/** What writes a holder's parts (`culled-poses.ts`, `u32-runs.ts`), and is told of its set made again */
export interface PoseHolderHost {
  readonly expander: CulledPoseExpander;
  readonly runWriter: U32RunWriter;
  dispatchItems(kernel: ComputeKernel, n: number): void;
  /**
   * the holder's `data` is another (its set grown for another object, or made smaller), its rows to be written there;
   * `moved`: the `firsts` of its parts too (made smaller), or the cells of some (`holdCells`), what it culled culled
   * again, its cells asked for again
   */
  onMove(moved: boolean): void;
}

/**
 * The blocks a set is made with room for at most, as many as take a `blockShare`th of its slots (one where that is less);
 * the share of its slots a set is made larger by at most for all particles of its list (the rest of a layer, in other
 * objects); the bytes from which on a set is made smaller where half of them or more are free, once nothing more was let
 * go for `trimIdleMs` (at once where no part is kept): an object that goes on to another set is followed by the others
 * where their list is posed anew
 */
export const PoseSetLimits = {
  blocks: 32,
  blockShare: 32,
  slackShare: 16,
  trimBytes: 1 << 22,
  trimIdleMs: ScratchIdleMs,
};

/** bytes a slot: its part's number and its pose */
const SlotBytes = 36;
/** vec4s the blocks' places and sizes are multiples of */
const BlockAlignment = StorageViewAlignment / 16;

interface Part {
  readonly slots: CulledPoseSlots;
  readonly number: number;
  first: number;
  /** the objects holding it */
  holders: number;
}

/** Per slot its instance's cell (`PoseHolder.holdCells`) */
interface PoseCells {
  readonly grid: SceneGrid;
  buffer: StorageBuffer;
  /** its objects and the bit of its words that is each one's */
  readonly holders: Map<Holder, number>;
  /** per part whose cells are written by whom, and in which submission (`ComputeContext.submitCount`) */
  readonly placed: WeakMap<Part, { readonly by: Holder; readonly at: number }>;
}

interface PoseSet {
  /** the positions of the part its last object to add some began with: what objects find it by */
  key: InstancePoses['positions'];
  buffer: StorageBuffer;
  /** the vec4s of the blocks; the numbers after them, the poses last (`getPlaces`) */
  head: number;
  blocks: RangeAllocator;
  slots: RangeAllocator;
  /** by their particles (`getPartKey`) */
  readonly parts: Map<unknown, Part[]>;
  readonly numbers: PartNumbers;
  readonly holders: Set<Holder>;
  /** the cells its objects are given; others they had before (of another grid) are theirs till they let them go */
  cells?: PoseCells;
  trimTimer?: ReturnType<typeof setTimeout>;
}

interface Holder {
  readonly host: PoseHolderHost;
  set: PoseSet | undefined;
  parts: readonly Part[];
  numbers: Uint32Array;
  firsts: Uint32Array;
  rowCount: number;
  /** its block's first vec4 and its size, -1 and 0 without */
  block: number;
  blockSize: number;
  /** the set's buffer from its block on, none where either changed (`place`) */
  data: StorageBuffer | undefined;
  cells: PoseCells | undefined;
}

/** `cells` in place of those `h` has, let go with their last holder; false where every bit of theirs is another's */
function setCells(h: Holder, cells: PoseCells | undefined) {
  const last = h.cells;
  if (last === cells) return true;
  if (cells) {
    const taken = new Set(cells.holders.values());
    let bit = SharedCellBits;
    while (taken.has(bit)) bit += 1;
    if (bit > 31) return false;
    cells.holders.set(h, bit);
  }
  h.cells = cells;
  last?.holders.delete(h);
  if (last?.holders.size === 0) {
    last.buffer.destroy();
    if (h.set?.cells === last) h.set.cells = undefined;
  }
  return true;
}

/** The numbers of a set's parts: the least free one taken, an object's rows reach its largest */
interface PartNumbers {
  take(): number;
  free(n: number): void;
  /** the rows up to the largest number of `count` more taken now */
  getReach(count: number): number;
}

function createPartNumbers(): PartNumbers {
  const used: boolean[] = [];
  let least = 0;
  return {
    take() {
      while (used[least]) ++least;
      used[least] = true;
      return least++;
    },
    free(n) {
      used[n] = false;
      if (n < least) least = n;
    },
    getReach(count) {
      if (count === 0) return 0;
      let n = least;
      for (let left = count; left > 0; ++n) if (!used[n]) left -= 1;
      return n;
    },
  };
}

const alignTo = (n: number, a: number) => Math.ceil(n / a) * a;
const getBlockSize = (rows: number) => alignTo(1 + rows * CulledSegmentVec4s, BlockAlignment);
/** the first vec4s of a set's numbers and poses, and its end; `capacity` a multiple of 4 */
const getPlaces = (head: number, capacity: number) => {
  const poses = head + capacity / 4;
  return { numbers: head, poses, end: poses + 2 * capacity };
};

const getPartKey = ({ poses }: CulledPoseSlots) => poses.indices ?? poses.first ?? 0;

/** Whether `a` and `b` are the same poses: of the same source, their arrays, range, center, scale and matrix */
function isSamePart(a: CulledPoseSlots, b: CulledPoseSlots) {
  const p = a.poses;
  const q = b.poses;
  if (a.ids !== b.ids || p.source !== q.source) return false;
  if (p.positions !== q.positions || p.rotations !== q.rotations) return false;
  if (p.scales !== q.scales || p.indices !== q.indices || (p.first ?? 0) !== (q.first ?? 0)) return false;
  if (!p.scales && (p.scale ?? 1) !== (q.scale ?? 1)) return false;
  if (!Vec3.exactEquals(p.center, q.center)) return false;
  const m = a.similarity?.matrix;
  const n = b.similarity?.matrix;
  return m === n || (!!m && !!n && Mat4.areEqual(m, n, 0));
}

/**
 * Per part of `parts` the one of `set` that is the same, none where it has none, and the slots of those. Each once: two
 * alike in an object (a list shown twice) are two segments, a row each
 */
function findParts(set: PoseSet, parts: readonly CulledPoseSlots[]) {
  const found = new Array<Part | undefined>(parts.length);
  const taken = new Set<Part>();
  let slots = 0;
  for (let k = 0; k < parts.length; ++k) {
    const part = set.parts.get(getPartKey(parts[k]))?.find((p) => !taken.has(p) && isSamePart(p.slots, parts[k]));
    if (!part) continue;
    taken.add(part);
    found[k] = part;
    slots += parts[k].ids;
  }
  return { set, found, slots };
}

/**
 * The vec4s for the blocks of a set of `slots` slots where `used` are held and one of `size` is to be: with room for more
 * of those (`PoseSetLimits`)
 */
function getHead(used: number, size: number, slots: number) {
  const { blocks, blockShare } = PoseSetLimits;
  const share = Math.floor((slots * SlotBytes) / 16 / blockShare / size);
  return used + size * Math.max(1, Math.min(blocks, share));
}

/** Whether half of a large set or more is free with `slots` of its slots in use */
function isSparse(set: PoseSet, slots = set.slots.used) {
  const size = set.head * 16 + set.slots.capacity * SlotBytes;
  return size >= PoseSetLimits.trimBytes && (set.blocks.used * 16 + slots * SlotBytes) * 2 <= size;
}

/** Whether a block of `rows` rows takes more than data of its own would, for an object of `count` parts and `slots` slots */
const isBlockLarger = (rows: number, count: number, slots: number) =>
  (getBlockSize(rows) - getBlockSize(count)) * 16 > slots * SlotBytes;

type PoseSets = ReturnType<typeof createPoseSets>;
const Sets = new WeakMap<ComputeContext, PoseSets>();

/** The sets of `compute` and what they hold, for tests */
export function getPoseSetStats(compute: ComputeContext) {
  return (Sets.get(compute)?.list ?? []).map(({ holders, parts, slots, buffer }) => ({
    holders: holders.size,
    parts: [...parts.values()].reduce((n, p) => n + p.length, 0),
    used: slots.used,
    capacity: slots.capacity,
    bytes: buffer.byteLength,
  }));
}

function setParts(h: Holder, parts: readonly Part[]) {
  h.parts = parts;
  h.numbers = Uint32Array.from(parts, (p) => p.number);
  h.firsts = Uint32Array.from(parts, (p) => p.first);
  h.rowCount = h.numbers.reduce((n, k) => Math.max(n, k + 1), 0);
}

function createPoseSets(compute: ComputeContext) {
  const list: PoseSet[] = [];

  /** the most slots a set of `head` vec4s of blocks can have */
  const getLimit = (head: number) =>
    Math.max(0, Math.floor((compute.maxStorageBufferSize - head * 16) / (SlotBytes * 4)) * 4);

  /** `getHead`'s vec4s, those for the one block alone where no more can be bound; none where not that */
  function fitHead(used: number, size: number, slots: number) {
    return [getHead(used, size, slots), used + size].find((head) => slots <= getLimit(head));
  }

  /** the slots of a set in need of `needed`: with those of all particles of the list where they are few more */
  function getCapacity(positions: InstancePoses['positions'], needed: number, head: number) {
    const particles = GridPositions.count(positions);
    const isFew = particles > needed && (particles - needed) * PoseSetLimits.slackShare <= needed;
    return Math.min(alignTo(isFew ? particles : needed, 4), getLimit(head));
  }

  const createBuffer = (head: number, capacity: number) =>
    compute.createBuffer(getPlaces(head, capacity).end * 16, 'culled instance data');

  const createCells = (capacity: number) => compute.createBuffer(Math.max(4, capacity) * 4, 'culled instance cells');

  /** the cells of `set`'s objects for `capacity` slots, let go where those moved (`rebuild`) */
  function rebuildCells(set: PoseSet, capacity: number, moved: boolean) {
    if (moved) {
      for (const h of set.holders) setCells(h, undefined);
      return;
    }
    if (capacity === set.slots.capacity) return;
    const all = new Set<PoseCells>();
    for (const h of set.holders) if (h.cells) all.add(h.cells);
    const before: StorageBuffer[] = [];
    for (const c of all) {
      const { buffer } = c;
      c.buffer = createCells(capacity);
      buffer.copyTo(c.buffer, 0, 0, Math.min(buffer.byteLength, c.buffer.byteLength));
      before.push(buffer);
    }
    if (before.length > 0) compute.submit();
    for (const b of before) b.destroy();
  }

  /** `h`'s data, its header by where the set's numbers and poses are from its block on */
  function place(h: Holder) {
    const { buffer, head, slots } = h.set!;
    const { numbers, poses } = getPlaces(head, slots.capacity);
    h.data ??= compute.createBufferView(buffer, h.block * 16);
    h.data.write(new Uint32Array([numbers - h.block, 1, poses - h.block, CulledSlotsFlag]));
  }

  /**
   * `set` made again, of `head` vec4s for blocks (not under those its objects have) and `capacity` slots, its parts
   * copied on the GPU, its objects but `own` told: larger, each part where it was, or with `isCompact`, the parts one
   * after another from the first, as few slots as those in use. The objects' blocks are not copied but written by them:
   * in a host's frame the copies run with its commands, after all that is written meanwhile
   */
  function rebuild(set: PoseSet, head: number, capacity: number, own?: Holder, isCompact = false) {
    const { buffer } = set;
    const from = getPlaces(set.head, set.slots.capacity);
    const to = getPlaces(head, capacity);
    // parts next to each other copied as one
    const copies: { readonly from: number; readonly to: number; count: number }[] = [];
    let used = 0;
    let moved = false;
    for (const p of [...set.parts.values()].flat().sort((a, b) => a.first - b.first)) {
      const first = isCompact ? used : p.first;
      const last = copies[copies.length - 1];
      if (last && last.from + last.count === p.first) last.count += p.slots.ids;
      else copies.push({ from: p.first, to: first, count: p.slots.ids });
      if (p.first !== first) moved = true;
      p.first = first;
      used += p.slots.ids;
    }
    // nothing to keep: not both in memory
    if (used === 0) buffer.destroy();
    set.buffer = createBuffer(head, capacity);
    if (used > 0) {
      for (const c of copies) {
        buffer.copyTo(set.buffer, from.numbers * 16 + c.from * 4, to.numbers * 16 + c.to * 4, c.count * 4);
        buffer.copyTo(set.buffer, from.poses * 16 + c.from * 32, to.poses * 16 + c.to * 32, c.count * 32);
      }
      compute.submit();
      buffer.destroy();
    }
    rebuildCells(set, capacity, moved || used === 0);
    set.head = head;
    set.blocks = createRangeAllocator(head, BlockAlignment);
    if (isCompact) {
      set.slots = createRangeAllocator(capacity, 1);
      if (used > 0) set.slots.allocate(used);
    } else set.slots.grow(capacity);
    for (const h of set.holders) {
      h.data = undefined;
      if (h.blockSize > 0) h.block = set.blocks.allocate(h.blockSize);
      setParts(h, h.parts);
    }
    for (const h of set.holders) {
      if (h === own) continue;
      place(h);
      h.host.onMove(moved);
    }
  }

  /** `set` made smaller where it is sparse, once nothing more was let go for a while: between frames */
  function scheduleTrim(set: PoseSet) {
    if (!isSparse(set)) return;
    clearTimeout(set.trimTimer);
    set.trimTimer = setTimeout(() => {
      if (!isSparse(set)) return;
      let size = 0;
      for (const h of set.holders) size = Math.max(size, h.blockSize);
      const head = getHead(set.blocks.used - size, size, set.slots.used);
      rebuild(set, head, getCapacity(set.key, set.slots.used, head), undefined, true);
    }, PoseSetLimits.trimIdleMs);
    // not keeping Node (headless rendering, tests) alive: its timers are objects, browsers' numbers
    if (typeof set.trimTimer === 'object') set.trimTimer.unref();
  }

  function create(parts: readonly CulledPoseSlots[], count: number): PoseSet | undefined {
    const key = parts[0].poses.positions;
    const head = fitHead(0, getBlockSize(parts.length), count);
    if (head === undefined) return undefined;
    const capacity = getCapacity(key, count, head);
    const set: PoseSet = {
      key,
      buffer: createBuffer(head, capacity),
      head,
      blocks: createRangeAllocator(head, BlockAlignment),
      slots: createRangeAllocator(capacity, 1),
      parts: new Map(),
      numbers: createPartNumbers(),
      holders: new Set(),
    };
    list.push(set);
    return set;
  }

  /** `set`, without holders, let go */
  function remove(set: PoseSet) {
    clearTimeout(set.trimTimer);
    list.splice(list.indexOf(set), 1);
    set.buffer.destroy();
  }

  return { list, getLimit, fitHead, getCapacity, createCells, place, rebuild, scheduleTrim, create, remove };
}

/** A holder of poses in the sets of `compute` */
export function createPoseHolder(compute: ComputeContext, host: PoseHolderHost): PoseHolder {
  let sets = Sets.get(compute)!;
  if (!sets) Sets.set(compute, (sets = createPoseSets(compute)));

  const own: Holder = {
    host,
    set: undefined,
    parts: [],
    numbers: new Uint32Array(0),
    firsts: new Uint32Array(0),
    rowCount: 0,
    block: -1,
    blockSize: 0,
    data: undefined,
    cells: undefined,
  };

  /**
   * The set to hold `parts` (`total` slots) in, those it has (`findParts`): of the sets of the same particles the one
   * with the most of them that has room for the rest, or can grow and has half of them or no more than a pose a
   * particle then (a layer of some targets made first, one of the others next: those that draw all share both); else its
   * own where no other object's (a trajectory's frame: the poses in place of those before), else a new one
   */
  function pickSet(parts: readonly CulledPoseSlots[], total: number): ReturnType<typeof findParts> | undefined {
    const { positions } = parts[0].poses;
    const particles = GridPositions.count(positions);
    let best: ReturnType<typeof findParts> | undefined;
    for (const s of sets.list) {
      if (s.key !== positions) continue;
      const match = findParts(s, parts);
      if (best && match.slots <= best.slots) continue;
      const used = s.slots.used + total - match.slots;
      const canGrow = (match.slots * 2 >= total || used <= particles) && used <= sets.getLimit(s.head);
      if (used <= s.slots.capacity || canGrow) best = match;
    }
    if (best) return best;
    let set = own.set;
    if (set?.holders.size === 1 && total <= sets.getLimit(set.head)) set.key = positions;
    else set = sets.create(parts, total);
    return set && { set, found: [], slots: 0 };
  }

  function letGo(set: PoseSet, parts: readonly Part[]) {
    for (const p of parts) {
      p.holders -= 1;
      if (p.holders > 0) continue;
      set.slots.free(p.first, p.slots.ids);
      set.numbers.free(p.number);
      const key = getPartKey(p.slots);
      const alike = set.parts.get(key)!;
      if (alike.length === 1) set.parts.delete(key);
      else alike.splice(alike.indexOf(p), 1);
    }
  }

  function freeBlock(set: PoseSet) {
    if (own.block >= 0) set.blocks.free(own.block, own.blockSize);
    own.block = -1;
    own.blockSize = 0;
    own.data = undefined;
  }

  /** a block of `size` vec4s; false where the set can't have more */
  function allocateBlock(set: PoseSet, size: number) {
    freeBlock(set);
    let block = set.blocks.allocate(size);
    if (block < 0) {
      const { capacity } = set.slots;
      const head = sets.fitHead(set.blocks.used, size, capacity);
      if (head === undefined) return false;
      sets.rebuild(set, head, capacity, own);
      block = set.blocks.allocate(size);
    }
    own.block = block;
    own.blockSize = size;
    return true;
  }

  /**
   * The first of each of `counts` slots (0: none asked for), those that fit nowhere past the last in use, the set made
   * larger for them; none, all free again, where it can't have that many
   */
  function allocateSlots(set: PoseSet, counts: readonly number[]) {
    const firsts = counts.map((n) => (n > 0 ? set.slots.allocate(n) : -1));
    const rest = counts.reduce((sum, n, k) => sum + (firsts[k] < 0 ? n : 0), 0);
    if (rest === 0) return firsts;
    const needed = set.slots.end + rest;
    if (needed > sets.getLimit(set.head)) {
      firsts.forEach((first, k) => first >= 0 && set.slots.free(first, counts[k]));
      return undefined;
    }
    sets.rebuild(set, set.head, sets.getCapacity(set.key, needed, set.head), own);
    return firsts.map((first, k) => (first < 0 && counts[k] > 0 ? set.slots.allocate(counts[k]) : first));
  }

  function release() {
    const { set, parts } = own;
    if (!set) return;
    setCells(own, undefined);
    own.set = undefined;
    setParts(own, []);
    freeBlock(set);
    set.holders.delete(own);
    letGo(set, parts);
    if (set.holders.size === 0) sets.remove(set);
    else sets.scheduleTrim(set);
  }

  function holdCells(grid: SceneGrid) {
    if (grid.cellCount > 2 ** SharedCellBits) return undefined;
    const set = own.set!;
    if (!set.cells || !isGridAlike(set.cells.grid, grid)) {
      set.cells = { grid, buffer: sets.createCells(set.slots.capacity), holders: new Map(), placed: new WeakMap() };
    }
    const { cells } = set;
    if (!setCells(own, cells)) return undefined;
    const at = compute.submitCount;
    let isAgain = false;
    const placed = own.parts.map((p) => {
      const last = cells.placed.get(p);
      if (last && (last.by !== own || last.at !== at)) return true;
      if (last) isAgain = true;
      cells.placed.set(p, { by: own, at });
      return false;
    });
    // read meanwhile by others, maybe before they are written
    if (isAgain) for (const h of cells.holders.keys()) if (h !== own) h.host.onMove(true);
    return { grid: cells.grid, bit: cells.holders.get(own)!, placed };
  }

  function hold(parts: readonly CulledPoseSlots[]) {
    let total = 0;
    for (const p of parts) total += p.ids;
    const picked = total > 0 ? pickSet(parts, total) : undefined;
    if (!picked) {
      release();
      return false;
    }
    const { set, found } = picked;
    // before what is written: commands recorded and not submitted may read slots free by now
    compute.submit();
    // kept, whatever is let go
    const kept = found.filter((p) => !!p);
    for (const p of kept) p.holders += 1;
    if (own.set === set) letGo(set, own.parts);
    else {
      release();
      own.set = set;
      set.holders.add(own);
    }
    setParts(own, kept);
    const rows = Math.max(own.rowCount, set.numbers.getReach(parts.length - kept.length));
    if (isBlockLarger(rows, parts.length, total)) {
      release();
      return false;
    }
    // nothing kept: made smaller at once
    if (set.slots.used === 0 && isSparse(set, total)) {
      sets.rebuild(set, set.head, sets.getCapacity(set.key, total, set.head), own, true);
    }
    const firsts = allocateSlots(
      set,
      parts.map((p, k) => (found[k] ? 0 : p.ids)),
    );
    if (!firsts) {
      release();
      return false;
    }

    const added: Part[] = [];
    const held = parts.map((slots, k) => {
      if (found[k]) return found[k];
      const part: Part = { slots, number: set.numbers.take(), first: firsts[k], holders: 1 };
      const key = getPartKey(slots);
      const alike = set.parts.get(key);
      if (alike) alike.push(part);
      else set.parts.set(key, [part]);
      added.push(part);
      return part;
    });
    setParts(own, held);
    const size = getBlockSize(own.rowCount);
    if (size > own.blockSize && !allocateBlock(set, size)) {
      release();
      return false;
    }
    sets.place(own);
    sets.scheduleTrim(set);

    if (added.length > 0) {
      const { numbers, poses } = getPlaces(set.head, set.slots.capacity);
      const runs = added.map((p) => ({
        word: numbers * 4 + p.first,
        count: p.slots.ids,
        start: floatBits(p.number),
        step: 0,
        bits: 0,
      }));
      // submitted with the poses
      host.runWriter.write(set.buffer, runs, host.dispatchItems, false);
      const poseSlots = added.map((p) => ({ ...p.slots, base: 2 * p.first }));
      host.expander.expand({ poseSlots, slotFirst: poses }, set.buffer, host.dispatchItems);
    }
    return true;
  }

  return {
    get data() {
      return own.data!;
    },
    get numbers() {
      return own.numbers;
    },
    get firsts() {
      return own.firsts;
    },
    get rowCount() {
      return own.rowCount;
    },
    get particles() {
      return own.set ? GridPositions.count(own.set.key) : 0;
    },
    get cells() {
      return own.cells?.buffer;
    },
    holdCells,
    releaseCells() {
      setCells(own, undefined);
    },
    hold,
    release,
  };
}
