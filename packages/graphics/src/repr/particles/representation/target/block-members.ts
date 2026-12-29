/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { type ParticleList, ParticleValues } from '@molstar/model/model/particles/particle-list';
import { PagedCullPageBits, PagedCullPageSize } from '@molstar/graphics/gl/compute/paged-cull';
import {
  type PageMembers,
  packPageMembers,
  RunNumbers,
  ScaleByParticle,
} from '@molstar/graphics/gl/compute/page-members';
import type { TargetMemberPool, TargetNumbers } from './member-pool.js';
import type { StorePlacement } from './page-store.js';

/**
 * The members of a block's particles: one object for the stores of a list's layers that leave out the same targets and
 * scale the same (`StoreNumbers.findMembers`), held while one of them has the block (its targets' numbers with it)
 */
export interface BlockMembers {
  readonly list: ParticleList;
  readonly pages: readonly PageMembers[];
  /** member, instances: two a member */
  readonly members: Int32Array;
  /**
   * the targets it leaves out, and those it scales by their particles' radii (of a list that has some). Why not its
   * placement: it is a layer's, all of which it would hold once the layer is gone
   */
  readonly leftOut: readonly number[];
  readonly scaled: ReadonlySet<number>;
  /** its runs' largest scale (`ParticleList.scale`, `scales`: a coarse sample's particles drawn larger) */
  readonly maxScale: number;
  /** the stores with the block (`StoreNumbers`) */
  stores: number;
}

/**
 * scratch kept between blocks (grown, never shrunk): the runs (`RunNumbers` each), the members' instances by member
 * (all 0 between blocks) and the members counted
 */
let RunScratch = new Float64Array(256);
let MemberCountScratch = new Float64Array(64);
let TouchedScratch = new Int32Array(64);

/** The members of `list`'s particles, those of targets with none taken from `pool` */
export function createBlockMembers(
  list: ParticleList,
  placement: StorePlacement,
  pool: TargetMemberPool,
): BlockMembers {
  try {
    return create(list, placement, pool);
  } catch (e) {
    // the counts of one that failed cleared: left in the scratch, the next would count on without listing the member
    MemberCountScratch.fill(0);
    throw e;
  }
}

function create(list: ParticleList, placement: StorePlacement, pool: TargetMemberPool): BlockMembers {
  const n = list.count;
  const pageCount = Math.ceil(n / PagedCullPageSize);
  const accepts = placement.accepts;
  const radii = list.radii;
  const radiiByParticle = radii && !ParticleValues.isRuns(radii) ? (radii as Float32Array) : undefined;
  // a coarse sample's particles drawn larger (`ParticleList.scale`, or a run's own: `scales`)
  const listScale = list.scale !== undefined && list.scale > 0 ? list.scale : 1;
  const scales = list.scales;
  let maxScale = scales ? 0 : listScale;

  // the runs split at the pages' ends, in particle order: a page's consecutive (`pageRunStarts`) in one scratch; a
  // member's instances counted in an array by member, not a map: a run's cost (the yeast drawn whole by its tiles:
  // 2.29 M runs)
  const pageRunStarts = new Int32Array(pageCount + 1);
  let runs = RunScratch;
  let runN = 0;
  let counts = MemberCountScratch;
  let touched = TouchedScratch;
  let touchedN = 0;
  let lastPage = 0;
  // a target's member and its scaling by its radius once a target (twice the member, one more where scaled; -1 left
  // out), not once a run
  const ofTarget = new Map<number, number>();
  const leftOut: number[] = [];
  const scaled = new Set<number>();
  const visit = (s: number, e: number, target: number, runScale: number) => {
    let o = ofTarget.get(target);
    if (o === undefined) {
      if (accepts && !accepts(target)) {
        o = -1;
        leftOut.push(target);
      } else {
        const isScaled = !!radii && !!placement.scaleByRadius?.(target);
        if (isScaled) scaled.add(target);
        o = pool.acquire(target, placement.centerOf) * 2 + (isScaled ? 1 : 0);
      }
      ofTarget.set(target, o);
    }
    if (o < 0) return;
    const m = o >> 1;
    if (m >= counts.length) {
      const grown = new Float64Array(Math.max(m + 1, counts.length * 2));
      grown.set(counts);
      counts = MemberCountScratch = grown;
    }
    if (counts[m] === 0) {
      if (touchedN === touched.length) {
        const grown = new Int32Array(touchedN * 2);
        grown.set(touched);
        touched = TouchedScratch = grown;
      }
      touched[touchedN++] = m;
    }
    counts[m] += e - s;
    if (runScale > maxScale) maxScale = runScale;
    const isScaled = (o & 1) === 1;
    const runOwn = isScaled && !radiiByParticle ? ParticleValues.get(radii!, s) * runScale : runScale;
    // (one not above 0 is 1's: never taken for its particles')
    const scale = isScaled && radiiByParticle ? ScaleByParticle : runOwn > 0 ? runOwn : 1;
    for (let a = s; a < e; ) {
      const k = a >> PagedCullPageBits;
      const b = Math.min(e, (k + 1) << PagedCullPageBits);
      while (lastPage < k) pageRunStarts[++lastPage] = runN;
      if ((runN + 1) * RunNumbers > runs.length) {
        const grown = new Float64Array(runs.length * 2);
        grown.set(runs);
        runs = RunScratch = grown;
      }
      const q = runN * RunNumbers;
      runs[q] = a - (k << PagedCullPageBits);
      runs[q + 1] = b - a;
      runs[q + 2] = m;
      runs[q + 3] = scale;
      runN += 1;
      a = b;
    }
  };
  const targets = list.targets;
  if (ParticleValues.isRuns(targets)) {
    // the runs' arrays walked (no callback a run); a run's scale by the same runs where its scales are (a level's:
    // its targets' and its scales' runs one), else by its first particle
    const { offsets, values } = targets;
    const runScales = scales && ParticleValues.isRuns(scales) && scales.offsets === offsets ? scales.values : undefined;
    for (let r = 0, rl = values.length; r < rl; ++r) {
      const s = offsets[r];
      const e = offsets[r + 1];
      if (e <= s) continue;
      visit(s, e, values[r], runScales ? runScales[r] : scales ? ParticleValues.get(scales, s) : listScale);
    }
  } else {
    ParticleValues.forEachRun(targets, n, (s, e, target) =>
      visit(s, e, target, scales ? ParticleValues.get(scales, s) : listScale),
    );
  }
  while (lastPage < pageCount) pageRunStarts[++lastPage] = runN;

  const pages: PageMembers[] = [];
  for (let k = 0; k < pageCount; ++k) {
    const lo = k << PagedCullPageBits;
    const scaleOf = radiiByParticle
      ? (j: number) => radiiByParticle[lo + j] * (scales ? ParticleValues.get(scales, lo + j) : listScale)
      : undefined;
    const count = Math.min(PagedCullPageSize, n - lo);
    pages.push(packPageMembers(count, runs, pageRunStarts[k], pageRunStarts[k + 1], scaleOf));
  }
  const members = new Int32Array(touchedN * 2);
  for (let i = 0; i < touchedN; ++i) {
    const m = touched[i];
    members[i * 2] = m;
    members[i * 2 + 1] = counts[m];
    counts[m] = 0;
  }
  return { list, pages, members, leftOut, scaled, maxScale, stores: 0 };
}

/** Whether `block`'s members are those `placement` gives its list: the same targets left out, the same scaled */
export function hasMembersOf(block: BlockMembers, placement: StorePlacement, numbers: TargetNumbers) {
  const { members, leftOut, scaled, list } = block;
  for (const t of leftOut) if (!placement.accepts || placement.accepts(t)) return false;
  for (let i = 0; i < members.length; i += 2) {
    const target = numbers.getTarget(members[i]);
    if (placement.accepts && !placement.accepts(target)) return false;
    if (list.radii && !!placement.scaleByRadius?.(target) !== scaled.has(target)) return false;
  }
  return true;
}
