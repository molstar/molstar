/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { GridPositions } from '@molstar/core/math/geometry/grid-positions';
import type { Box3D } from '@molstar/core/math/geometry/primitives/box3d';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { Particle, type ParticleList } from '@molstar/model/model/particles/particle-list';
import { type DeferredPage, DeferredPageBits } from '@molstar/model/model/particles/particle-page-cache';
import { ParticleTiles } from '@molstar/model/model/particles/particle-tiles';
import {
  PagedCullPageBits,
  PagedFlagsWord,
  PagedRecordWords,
  PagedTemplatePage,
} from '@molstar/graphics/gl/compute/paged-cull';
import { forEachPageMember, type PageMembers } from '@molstar/graphics/gl/compute/page-members';
import { type BlockMembers, createBlockMembers } from './block-members.js';
import { TargetMemberPool } from './member-pool.js';
import {
  getFormat,
  getPageValues,
  type PageStoreFormat,
  type PageValues,
  readPosition,
  readRotation,
  writeBox,
  writeGivenBox,
  writeGrid,
  writeTilesBox,
} from './page-values.js';
import { StoreNumbers } from './store-numbers.js';

// A slot list's particles in pages of a fixed size, for a GPU that culls them and composes their poses (no instance
// data on the CPU): a slot list's page (a tile) its store pages, each its first slot, its values as stored (positions,
// rotations: `page-values.ts`), its members packed (`PageMembers`) and a record (its grid, its count, its slots, its
// box). A tile let go its pages free-listed: fixed size, no compaction. What changed (`takeChanges`) what a GPU uploads.

export const StorePageBits = PagedCullPageBits;
// a store page a deferred list's page (`DeferredPageSize`): read through its cache as one
if (StorePageBits !== DeferredPageBits) throw new Error("particle page store: its page not a deferred list's");
/** particles a store page */
export const StorePageSize = 1 << StorePageBits;
/**
 * words of a page's record: its grid's origin and step (f32; a step 0 for float positions), its members' scales' word
 * and runs (`PageMembers`), its count and slot base (u32), its box's min (f32), none, its box's max (f32), its flags
 * (u32: `TemplatePage`)
 */
export const PageRecordWords = PagedRecordWords;
/** a record's flags word */
export const PageFlagsWord = PagedFlagsWord;
/**
 * a page of a template's particles (a nested list's, `ParticleNesting`): in its template's frame, drawn by its copies
 * alone (not an active page of its own)
 */
export const TemplatePage = PagedTemplatePage;
/** floats of a copy's pose (`StoreCopies.poses`): `t = p - R c` (`c` the template's center) and its scale 1, `q` */
export const CopyPoseFloats = 8;
/**
 * A template's copies (a nested list's top particles placing it): their top particles and poses (`CopyPoseFloats`
 * each: a copy's instance of template particle `x` at `t + R_c (t_x + s_x R_x c_x)`, its rotation `q_c q_x`)
 */
export interface StoreCopies {
  readonly tops: Int32Array;
  readonly poses: Float32Array;
  /**
   * a template's coarse level of its own (`ParticleNesting.getTemplateLevels`: from 1; 0 or none the template), its
   * copies the template's: a copy drawn at one level by its distance (`PagedCullView.coarse`); `levels` the
   * template's coarse levels, `center` its center (in its frame) and `spacing` its particles' (what picks a level)
   */
  readonly level?: number;
  readonly levels?: number;
  readonly center?: ArrayLike<number>;
  readonly spacing?: number;
  /** its template's particles' centers' distance from `center` at most: a copy out of view culled whole */
  readonly radius?: number;
}

/** A slot list's page in the store: its store pages, and its members' instances (what a let go takes back) */
export interface StoreBlock {
  readonly key: number;
  /** a template's particles (`TemplatePage`): drawn by its copies (`ParticlePageStore.getCopies`) */
  readonly template?: boolean;
  /** its first slot */
  readonly start: number;
  /** its particles (its list's) */
  readonly count: number;
  readonly pages: Int32Array;
  /** member, instances: two a member */
  readonly members: Int32Array;
  /** its runs' largest scale (`BlockMembers`) */
  readonly maxScale: number;
}

/** What changed since the last `takeChanges`: what a GPU uploads */
export interface PageStoreChanges {
  /** the pages written (their values and records) */
  readonly written: number[];
  /** the pages let go (their records cleared) */
  readonly released: number[];
  /** the templates' copies set or let go (by their blocks' keys) */
  readonly copies: number[];
  /** the members whose instances came or went */
  readonly members: Set<number>;
  /** the members freed (their last instance gone) */
  readonly freed: number[];
  /** the pages' capacity grown (its buffers larger) */
  grown: boolean;
}

/**
 * the most pages a store that grows is given past those it needs (8.4 M particles). Why at most: each particle's color
 * and marker have room for every page there may be, a representation each (40 KB a page: the yeast cell's 5,640 pages
 * in room for 8,192, 300 MB of three nothing used)
 */
export const StoreSparePages = 1024;

export interface PageStoreOptions {
  /** the pages there is room for at first (`countStorePages`: a list's) */
  readonly pageCapacity?: number;
  /** a deferred list's read failing: told once a list (by default a console warning), its page read again later */
  readonly onReadError?: (list: ParticleList, error: unknown) => void;
  /** the clock a failed read's retry waits by (ms, `performance.now` by default) */
  readonly now?: () => number;
  /** the numbers of its pages and members, other stores' too (a list's layers); none: its own */
  readonly numbers?: StoreNumbers;
}

/** a failed page read's first wait before it is read again (ms), doubled each failure up to `PageReadRetryMaxMs` */
export const PageReadRetryMs = 250;
export const PageReadRetryMaxMs = 30_000;

function emptyChanges(): PageStoreChanges {
  return { written: [], released: [], copies: [], members: new Set(), freed: [], grown: false };
}

/** A tile's placement of its targets: a target's center (where a particle places it) and whether it scales by radius */
export interface StorePlacement {
  centerOf(target: number): Vec3;
  scaleByRadius?(target: number): boolean;
  /** whether the store holds `target`'s particles (all without): the others left out */
  accepts?(target: number): boolean;
  /**
   * what its centers are of (a list's targets): the same object, the same centers, not compared one by one
   * (`StoreNumbers.getContents`)
   */
  readonly targets?: ReadonlyMap<number, unknown>;
}

export class ParticlePageStore {
  /** the store's values' format: its first list's */
  format: PageStoreFormat | undefined;
  readonly numbers: StoreNumbers;
  /** the targets' members */
  readonly pool: TargetMemberPool;
  /** whose its numbers are and per page what it is of (`PagedCullSource.shared`), where other stores may have them */
  readonly shared: { readonly numbers: StoreNumbers; readonly contents: (object | undefined)[] } | undefined;
  /** the largest scale of a list added (`ParticleList.scale`, 1 at least): what pads the object's bounds */
  maxScale = 1;
  /** the page records (`PageRecordWords` words a page), as words and as floats */
  records: Uint32Array;
  recordFloats: Float32Array;
  /** per page its particles' members (none: a free page): one object for the stores that have them the same */
  readonly members: (PageMembers | undefined)[] = [];
  /** per page its values as uploaded (none: a free page, or a deferred list's page not read: `requestValues`) */
  values: (PageValues | undefined)[] = [];
  /**
   * per page of a deferred list (`Particle.DeferredParticles`): its list, its range and page in it, its read in flight
   * (its values read through the list's cache, `readPage`: kept there, one copy for every store)
   */
  private readonly deferredPages = new Map<
    number,
    {
      readonly list: ParticleList;
      readonly lo: number;
      readonly hi: number;
      readonly page: number;
      reading?: Promise<void>;
      /** its reads failed in a row, and when it is read again (`now`): not every frame the cull wants it */
      failures?: number;
      retryAt?: number;
    }
  >();
  private readonly onReadError: (list: ParticleList, error: unknown) => void;
  private readonly now: () => number;
  /** the lists whose read failure was told (`onReadError`) */
  private readonly toldFailures = new WeakSet<ParticleList>();
  /** the pages there are (used and free, or another store's): `[0, pageCount)` */
  pageCount = 0;

  private readonly blocks = new Map<number, StoreBlock>();
  private readonly blockMembers = new Map<number, BlockMembers>();
  private readonly copies = new Map<number, StoreCopies>();
  /** per template block its members' instances counted this many times (its copies'; 1 as added, before any) */
  private readonly copyFactors = new Map<number, number>();
  private changes = emptyChanges();

  constructor(options: PageStoreOptions = {}) {
    const pages = Math.max(4, options.pageCapacity ?? 16);
    this.numbers = options.numbers ?? new StoreNumbers();
    this.numbers.open();
    this.pool = new TargetMemberPool(this.numbers.targets);
    this.shared = this.numbers.isShared ? { numbers: this.numbers, contents: [] } : undefined;
    this.onReadError =
      options.onReadError ??
      ((list, error) => console.warn(`particle list '${list.label}': a page's read failed, read again later`, error));
    this.now = options.now ?? (() => performance.now());
    this.records = new Uint32Array(pages * PageRecordWords);
    this.recordFloats = new Float32Array(this.records.buffer);
  }

  get pageCapacity() {
    return this.records.length / PageRecordWords;
  }

  getBlock(key: number) {
    return this.blocks.get(key);
  }

  /** the blocks, iterated anew each time (colors of several levels: a pass each) */
  get blockList(): Iterable<StoreBlock> {
    return { [Symbol.iterator]: () => this.blocks.values() };
  }

  /** What changed since the last look, cleared */
  takeChanges(): PageStoreChanges {
    const c = this.changes;
    this.changes = emptyChanges();
    return c;
  }

  /**
   * The flat `list`'s particles as a block of `key` (a slot list's page: its slots from `start`), its targets' members
   * made where they have none (their centers `placement`'s); the particles of targets the placement does not accept in
   * no run (their pages' slots, drawn by none). `template`: a template's particles (a nested list's leaf list,
   * `ParticleNesting.getLeafList`: its targets in the flattened list's ids), its pages `TemplatePage`, drawn by its
   * copies (`setCopies`)
   */
  add(
    key: number,
    list: ParticleList,
    start: number,
    placement: StorePlacement,
    box?: Box3D,
    template = false,
  ): StoreBlock {
    if (this.blocks.has(key)) throw new Error(`particle page store: a block of ${key} already`);
    const format = (this.format ??= getFormat(list));
    const { numbers, pool } = this;
    let members = numbers.findMembers(key, list, placement);
    if (members) {
      for (let i = 0; i < members.members.length; i += 2) {
        pool.acquire(numbers.targets.getTarget(members.members[i]), placement.centerOf);
      }
    } else members = createBlockMembers(list, placement, pool);
    // the largest a coarse sample's particles are drawn (`ParticleList.scale`, `scales`)
    if (members.maxScale > this.maxScale) this.maxScale = members.maxScale;

    // a deferred list's pages (a pack opened by range): their boxes its tiles' (the directory's, the union of those a
    // page holds: conservative), their values read when asked (`requestValues`)
    const deferred = Particle.getDeferred(list);
    const directory = deferred ? ParticleTiles.getDirectory(list) : undefined;
    if (deferred && !box && !directory) throw new Error('particle page store: a deferred list without its tiles');
    const n = list.count;
    const pageCount = members.pages.length;
    const pages = Int32Array.from(numbers.acquirePages(key, pageCount, list).slice(0, pageCount));
    const contents = this.shared && numbers.getContents(key, list, placement);
    let tile = 0;
    for (let k = 0; k < pageCount; ++k) {
      const p = pages[k];
      this.ensurePage(p);
      if (contents) this.shared!.contents[p] = contents[k];
      const lo = k << StorePageBits;
      const hi = Math.min(n, lo + StorePageSize);
      const o = p * PageRecordWords;
      const r = this.records;
      const f = this.recordFloats;
      const values = deferred ? undefined : getPageValues(list, format, lo, hi);
      writeGrid(list, f, o);
      const of = members.pages[k];
      r[o + 4] = of.scales;
      r[o + 5] = of.runCount;
      r[o + 6] = hi - lo;
      r[o + 7] = start + lo;
      r[o + PageFlagsWord] = template ? TemplatePage : 0;
      // the list's box where given (a tile's: its tiling's), each of its pages' (larger than a page's own: what predicts
      // its members' draws, never fewer); else its particles' (a pass over the page's words)
      if (box) writeGivenBox(box, f, o);
      else if (values) writeBox(values.positions, format, f, o, hi - lo);
      else tile = writeTilesBox(directory!, tile, lo, hi, f, o);
      this.values[p] = values;
      this.members[p] = of;
      if (deferred) this.deferredPages.set(p, { list, lo, hi, page: k });
      this.changes.written.push(p);
    }
    for (let i = 0; i < members.members.length; i += 2) {
      const m = members.members[i];
      pool.counts[m] += members.members[i + 1];
      this.changes.members.add(m);
    }
    const { maxScale } = members;
    const block = { key, start, count: n, pages, members: members.members, maxScale, ...(template && { template }) };
    // held as the block is there (a list refused above: none)
    numbers.holdMembers(key, members);
    this.blockMembers.set(key, members);
    this.blocks.set(key, block);
    return block;
  }

  /**
   * Page `p`'s values read where they are not (a deferred list's page: `Particle.DeferredParticles`), through its
   * list's cache (`readPage`: once while in flight, kept there): the read (its values set when it arrives, where the
   * page is still that list's; set at once where kept); undefined where the page has its values or is not deferred, or
   * its read failed and is waited for (`PageReadRetryMs`, doubled a failure: told once a list, `onReadError`)
   */
  requestValues(p: number): Promise<void> | undefined {
    const d = this.deferredPages.get(p);
    if (!d || this.values[p]) return undefined;
    const deferred = Particle.getDeferred(d.list)!;
    const kept = deferred.getPage(d.page);
    if (kept) {
      this.values[p] = this.pageValues(d.list, kept, d.hi - d.lo);
      return Promise.resolve();
    }
    if (d.reading) return d.reading;
    if (d.retryAt !== undefined && this.now() < d.retryAt) return undefined;
    d.reading = deferred.readPage(d.page).then(
      (read) => {
        d.reading = undefined;
        d.failures = d.retryAt = undefined;
        if (this.deferredPages.get(p) !== d) return;
        this.values[p] = this.pageValues(d.list, read, d.hi - d.lo);
      },
      (error) => {
        // read again when asked, after a wait
        d.reading = undefined;
        d.failures = (d.failures ?? 0) + 1;
        d.retryAt = this.now() + Math.min(PageReadRetryMaxMs, PageReadRetryMs * 2 ** (d.failures - 1));
        if (this.deferredPages.get(p) !== d || this.toldFailures.has(d.list)) return;
        this.toldFailures.add(d.list);
        this.onReadError(d.list, error);
      },
    );
    return d.reading;
  }

  /** a deferred page's values as read (`read`), in the store's format: a view of them where it is theirs, else a copy */
  private pageValues(list: ParticleList, read: DeferredPage, count: number) {
    const grid = list.coordinates;
    // the read's words on the list's grid, as `getPageValues` takes a list's
    const page = {
      coordinates: GridPositions.is(grid) ? { ...grid, data: read.positions } : read.positions,
      rotations: read.rotations,
    } as ParticleList;
    return getPageValues(page, this.format!, 0, count);
  }

  /**
   * Page `p`'s values given up where they are a deferred list's (a culler wrote them: its copy on the GPU): kept by its
   * list's cache within its bytes, read again when asked past them (`requestValues`)
   */
  releaseValues(p: number) {
    if (!this.values[p] || !this.deferredPages.has(p)) return;
    this.values[p] = undefined;
  }

  /** The block of `key` let go: its pages free, its members' counts less, a member of none freed */
  remove(key: number) {
    const block = this.blocks.get(key);
    if (!block) return;
    this.blocks.delete(key);
    if (this.copies.delete(key)) this.changes.copies.push(key);
    const factor = this.copyFactors.get(key) ?? 1;
    this.copyFactors.delete(key);
    for (const p of block.pages) {
      const o = p * PageRecordWords;
      this.records.fill(0, o, o + PageRecordWords);
      this.values[p] = undefined;
      this.members[p] = undefined;
      this.deferredPages.delete(p);
      if (this.shared) this.shared.contents[p] = undefined;
      this.changes.released.push(p);
    }
    this.releaseBlock(key);
    const { members } = block;
    for (let i = 0; i < members.length; i += 2) {
      const m = members[i];
      this.pool.counts[m] -= members[i + 1] * factor;
      this.changes.members.add(m);
      if (this.pool.counts[m] === 0) {
        this.pool.release(m);
        this.changes.freed.push(m);
      }
    }
  }

  /** the block of `key`'s members and pages' numbers let go */
  private releaseBlock(key: number) {
    this.numbers.releaseMembers(key, this.blockMembers.get(key)!);
    this.blockMembers.delete(key);
    this.numbers.releasePages(key);
  }

  /**
   * The copies of template block `key` (`StoreCopies`): what draws it, replacing any it had; its members' instances
   * its particles' times the copies (a member of none of them freed)
   */
  setCopies(key: number, copies: StoreCopies) {
    const block = this.blocks.get(key);
    if (!block?.template) throw new Error(`particle page store: no template block of ${key}`);
    if (copies.poses.length !== copies.tops.length * CopyPoseFloats)
      throw new Error('particle page store: a copy pose a top particle');
    // a template of no copies is none: not placed (`addNested` makes a template's block where a copy places it)
    if (copies.tops.length === 0) throw new Error('particle page store: a template of no copies');
    this.copies.set(key, copies);
    this.changes.copies.push(key);
    const before = this.copyFactors.get(key) ?? 1;
    const after = copies.tops.length;
    this.copyFactors.set(key, after);
    if (before === after) return;
    const { members } = block;
    for (let i = 0; i < members.length; i += 2) {
      const m = members[i];
      this.pool.counts[m] += members[i + 1] * (after - before);
      this.changes.members.add(m);
      if (this.pool.counts[m] === 0) {
        this.pool.release(m);
        this.changes.freed.push(m);
      }
    }
  }

  /** the times template block `key`'s members' instances are counted (its copies; 1 before any) */
  getCopyFactor(key: number) {
    return this.copyFactors.get(key) ?? 1;
  }

  getCopies(key: number): StoreCopies | undefined {
    return this.copies.get(key);
  }

  /** the templates' blocks' keys with copies */
  get copyKeys(): Iterable<number> {
    return this.copies.keys();
  }

  /** the templates with copies: their pages and copies (`PagedCullSource.templates`), by their blocks' keys' order */
  get templates(): { readonly key: number; readonly pages: Int32Array; readonly copies: StoreCopies }[] {
    const out: { key: number; pages: Int32Array; copies: StoreCopies }[] = [];
    for (const [key, copies] of this.copies) {
      const block = this.blocks.get(key);
      if (block) out.push({ key, pages: block.pages, copies });
    }
    return out;
  }

  /**
   * The poses of template block `key`'s instances in each of its copies (`compose`'s composed with each copy's: `t_c +
   * R_c t_x`, the scale `s_x`, `q_c q_x`), copy by copy, a copy's by its template's order; their copies' top particles,
   * slots (the template particle's) and members: the CPU's expansion (tests, a CPU reference of the GPU's)
   */
  composeCopies(key: number) {
    const block = this.blocks.get(key)!;
    const copies = this.copies.get(key);
    const base = this.compose(block);
    const n = base.slots.length;
    const k = copies ? copies.tops.length : 0;
    const poses = new Float32Array(n * k * 8);
    const tops = new Int32Array(n * k);
    const slots = new Int32Array(n * k);
    const members = new Int32Array(n * k);
    for (let c = 0; c < k; ++c) {
      const cp = copies!.poses;
      const o = c * CopyPoseFloats;
      const tx = cp[o];
      const ty = cp[o + 1];
      const tz = cp[o + 2];
      const qx = cp[o + 4];
      const qy = cp[o + 5];
      const qz = cp[o + 6];
      const qw = cp[o + 7];
      for (let i = 0; i < n; ++i) {
        const b = i * 8;
        const out = (c * n + i) * 8;
        // R_c t_x: t + 2 w (q x t) + 2 q x (q x t)
        const vx = base.poses[b];
        const vy = base.poses[b + 1];
        const vz = base.poses[b + 2];
        const ax = 2 * (qy * vz - qz * vy);
        const ay = 2 * (qz * vx - qx * vz);
        const az = 2 * (qx * vy - qy * vx);
        poses[out] = tx + vx + qw * ax + (qy * az - qz * ay);
        poses[out + 1] = ty + vy + qw * ay + (qz * ax - qx * az);
        poses[out + 2] = tz + vz + qw * az + (qx * ay - qy * ax);
        poses[out + 3] = base.poses[b + 3];
        // q_c q_x
        const bx = base.poses[b + 4];
        const by = base.poses[b + 5];
        const bz = base.poses[b + 6];
        const bw = base.poses[b + 7];
        poses[out + 4] = qw * bx + qx * bw + qy * bz - qz * by;
        poses[out + 5] = qw * by - qx * bz + qy * bw + qz * bx;
        poses[out + 6] = qw * bz + qx * by - qy * bx + qz * bw;
        poses[out + 7] = qw * bw - qx * bx - qy * by - qz * bz;
        tops[c * n + i] = copies!.tops[c];
        slots[c * n + i] = base.slots[i];
        members[c * n + i] = base.members[i];
      }
    }
    return { tops, slots, members, poses };
  }

  /**
   * The poses of `block`'s instances (`t = p - s R c` and `s`, the unit quaternion: eight floats each) with their
   * slots and members, by page and particle (those of no member left out): the CPU's composition (a CPU cull, tests)
   */
  compose(block: StoreBlock) {
    const format = this.format!;
    let total = 0;
    for (let i = 1; i < block.members.length; i += 2) total += block.members[i];
    const slots = new Int32Array(total);
    const members = new Int32Array(total);
    const poses = new Float32Array(total * 8);
    const p = Vec3();
    const c = Vec3();
    let o = 0;
    for (const page of block.pages) {
      const r = page * PageRecordWords;
      const f = this.recordFloats;
      const values = this.values[page]!;
      const count = this.records[r + 6];
      const slotBase = this.records[r + 7];
      forEachPageMember(this.members[page]!, count, (j, m, s) => {
        readPosition(values.positions, format, f, r, j, p);
        const q = readRotation(values.rotations, format, j);
        const centers = this.pool.centers;
        Vec3.set(c, centers[m * 3], centers[m * 3 + 1], centers[m * 3 + 2]);
        writePose(poses, o * 8, p, s, q, c);
        slots[o] = slotBase + j;
        members[o] = m;
        o += 1;
      });
    }
    return { slots, members, poses };
  }

  /** The store let go: its pages' and members' numbers with it, free where no other has them */
  dispose() {
    for (const key of this.blocks.keys()) this.releaseBlock(key);
    this.blocks.clear();
    this.pool.dispose();
    this.numbers.close();
  }

  /** a record for page `p` */
  private ensurePage(p: number) {
    this.pageCount = Math.max(this.pageCount, p + 1);
    if (p >= this.pageCapacity) {
      const capacity = Math.max(p + 1, this.pageCapacity + Math.min(this.pageCapacity, StoreSparePages));
      const records = new Uint32Array(capacity * PageRecordWords);
      records.set(this.records);
      this.records = records;
      this.recordFloats = new Float32Array(records.buffer);
      this.changes.grown = true;
    }
  }
}

/** the pages the store takes for `counts`: the particles of each block added (`ParticlePageStore.add`) */
export function countStorePages(counts: Iterable<number>) {
  let pages = 0;
  for (const n of counts) pages += Math.ceil(n / StorePageSize);
  return pages;
}

/**
 * A copy's pose (`CopyPoseFloats`) at `o` of `out`: a top particle at `p` turned by `q` (unit) placing a template about
 * its center `c` (`t = p - R c`, scale 1)
 */
export function writeCopyPose(out: Float32Array, o: number, p: Vec3, q: ArrayLike<number>, c: Vec3) {
  writePose(out, o, p, 1, [q[0], q[1], q[2], q[3]], c);
}

/** `t = p - s R c` and `s`, then the quaternion, at `o` of `out` (`R c`: `c + 2 w (q × c) + 2 q × (q × c)`) */
function writePose(out: Float32Array, o: number, p: Vec3, s: number, q: number[], c: Vec3) {
  const [qx, qy, qz, qw] = q;
  const tx = 2 * (qy * c[2] - qz * c[1]);
  const ty = 2 * (qz * c[0] - qx * c[2]);
  const tz = 2 * (qx * c[1] - qy * c[0]);
  const rx = c[0] + qw * tx + (qy * tz - qz * ty);
  const ry = c[1] + qw * ty + (qz * tx - qx * tz);
  const rz = c[2] + qw * tz + (qx * ty - qy * tx);
  out[o] = p[0] - s * rx;
  out[o + 1] = p[1] - s * ry;
  out[o + 2] = p[2] - s * rz;
  out[o + 3] = s;
  out[o + 4] = qx;
  out[o + 5] = qy;
  out[o + 6] = qz;
  out[o + 7] = qw;
}
