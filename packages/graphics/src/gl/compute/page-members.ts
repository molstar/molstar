/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

/**
 * The members (`ParticlePageStore.pool`) and scales of a store page's particles, packed: what the cull and the compose
 * read of a particle beside its values (`membershipOf`), in a block of its own in the values' buffer
 * (`paged-poses.ts`). Made once for a list's layers (`BlockMembers`)
 */
export interface PageMembers {
  /**
   * its runs, a word each: the first particle in the high half, the member in the low (`NoPageMember` a run of none),
   * a run's end the next one's first; or a member a particle, two a word, the even ones low. Then its scales (floats)
   */
  readonly words: Uint32Array;
  /** its runs; 0 a member a particle */
  readonly runCount: number;
  /** the word its scales begin at, one a run or a particle; 0 none (all 1) */
  readonly scales: number;
  /** its members, once each */
  readonly list: Int32Array;
  /** its instances' largest scale */
  readonly maxScale: number;
}

/** no member: a particle the placement leaves out. A store's members are fewer (`PagedMaxMembers`) */
export const NoPageMember = 0xffff;
/** a run's scale by its particles' (`packPageMembers`' `scaleOf`) */
export const ScaleByParticle = -1;
/** numbers a run as given to `packPageMembers`: its first in its page, its count, its member, its scale */
export const RunNumbers = 4;
/**
 * a page of more runs than its particles by this holds a member a particle: the runs would be smaller still, but are
 * searched by each particle and counted a run at a time (`workgroupKey`)
 */
const RunsShare = 8;

/** per member the page that last listed it (`stamp`) */
const stamps = new Int32Array(NoPageMember + 1);
let stamp = 0;
let listed = new Int32Array(64);

/**
 * The members of a page of `count` particles, its runs `[lo, hi)` of `runs` (`RunNumbers` each, by their first, none
 * for a particle left out), a scale above 0, or `ScaleByParticle` its particles' own by `scaleOf` (one not above 0: 1)
 */
export function packPageMembers(
  count: number,
  runs: ArrayLike<number>,
  lo: number,
  hi: number,
  scaleOf?: (j: number) => number,
): PageMembers {
  if (stamp === 0x7fffffff) {
    stamps.fill(0);
    stamp = 0;
  }
  stamp += 1;
  let members = 0;
  let runCount = 0;
  let end = 0;
  let isScaled = false;
  let isByParticle = false;
  for (let k = lo; k < hi; ++k) {
    const o = k * RunNumbers;
    if (runs[o] > end) runCount += 1;
    runCount += 1;
    end = runs[o] + runs[o + 1];
    if (runs[o + 3] === ScaleByParticle) isScaled = isByParticle = true;
    else if (runs[o + 3] !== 1) isScaled = true;
    const m = runs[o + 2];
    if (stamps[m] === stamp) continue;
    stamps[m] = stamp;
    if (members === listed.length) {
      const grown = new Int32Array(members * 2);
      grown.set(listed);
      listed = grown;
    }
    listed[members++] = m;
  }
  if (end < count) runCount += 1;
  if (runCount > count / RunsShare) isByParticle = true;

  const scales = isByParticle ? Math.ceil(count / 2) : runCount;
  const words = new Uint32Array(scales + (!isScaled ? 0 : isByParticle ? count : runCount));
  const scale = isScaled ? new Float32Array(words.buffer, scales * 4).fill(1) : undefined;
  let maxScale = 0;
  if (isByParticle) {
    const by = new Uint16Array(words.buffer, 0, count).fill(NoPageMember);
    for (let k = lo; k < hi; ++k) {
      const o = k * RunNumbers;
      const e = runs[o] + runs[o + 1];
      by.fill(runs[o + 2], runs[o], e);
      if (runs[o + 3] === ScaleByParticle) {
        for (let j = runs[o]; j < e; ++j) {
          const s = scaleOf!(j);
          if (s > 0) scale![j] = s;
          if (scale![j] > maxScale) maxScale = scale![j];
        }
      } else {
        const s = runs[o + 3];
        scale?.fill(s, runs[o], e);
        if (s > maxScale) maxScale = s;
      }
    }
  } else {
    let r = 0;
    let at = 0;
    for (let k = lo; k < hi; ++k) {
      const o = k * RunNumbers;
      if (runs[o] > at) words[r++] = ((at << 16) | NoPageMember) >>> 0;
      const s = runs[o + 3];
      if (scale) scale[r] = s;
      if (s > maxScale) maxScale = s;
      words[r++] = ((runs[o] << 16) | runs[o + 2]) >>> 0;
      at = runs[o] + runs[o + 1];
    }
    if (at < count) words[r++] = ((at << 16) | NoPageMember) >>> 0;
  }
  return {
    words,
    runCount: isByParticle ? 0 : runCount,
    scales: isScaled ? scales : 0,
    list: listed.slice(0, members),
    maxScale,
  };
}

/** `visit` for each of the page's `count` particles that has a member */
export function forEachPageMember(
  page: PageMembers,
  count: number,
  visit: (j: number, member: number, scale: number) => void,
) {
  const { words, runCount } = page;
  const scale = page.scales > 0 ? new Float32Array(words.buffer, words.byteOffset + page.scales * 4) : undefined;
  if (runCount === 0) {
    const by = new Uint16Array(words.buffer, words.byteOffset, count);
    for (let j = 0; j < count; ++j) if (by[j] !== NoPageMember) visit(j, by[j], scale ? scale[j] : 1);
    return;
  }
  for (let r = 0; r < runCount; ++r) {
    const m = words[r] & 0xffff;
    if (m === NoPageMember) continue;
    const end = r + 1 < runCount ? words[r + 1] >>> 16 : count;
    for (let j = words[r] >>> 16; j < end; ++j) visit(j, m, scale ? scale[r] : 1);
  }
}
