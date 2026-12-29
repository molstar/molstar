/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { getElementThreshold, getPairingThreshold } from '@molstar/model/model/structure/structure/unit/bonds/common';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { Scheduler } from '@molstar/core/task';
import { now } from '@molstar/core/util/now';
import { ParticleSites } from './particle-list.js';
import {
  forEachParticlePackedBond,
  ParticleBondBlockSites,
  type ParticlePackedBonds,
  packParticleBondsSteps,
} from './particle-packed-bonds.js';

// The bonds of a target's sites (`ParticleTarget` kind `sites`): a pack's where it has them, else found by distance (sites
// hold elements and positions, no atom names).

/** Bonds as pairs of sites, each once */
export interface ParticleSiteBonds {
  readonly count: number;
  readonly a: Uint32Array;
  readonly b: Uint32Array;
}

const Hydrogen = 1;
/** above every atomic number */
const Elements = 128;

/** the element's index in the thresholds' tables: hydrogen 0, an element not known -1 */
const getIndex = (element: number) => (element === 0 ? -1 : element === Hydrogen ? 0 : element);

let thresholdsSq: Float32Array | undefined;
/** by two atomic numbers the largest squared distance of a bond, -1 for none (hydrogens, elements not known) */
function getThresholdsSq() {
  if (thresholdsSq) return thresholdsSq;
  thresholdsSq = new Float32Array(Elements * Elements).fill(-1);
  for (let a = 1; a < Elements; ++a) {
    for (let b = a; b < Elements; ++b) {
      if (b === Hydrogen) continue;
      const i = getIndex(a);
      const j = getIndex(b);
      const t = getPairingThreshold(i, j, getElementThreshold(i), getElementThreshold(j));
      thresholdsSq[a * Elements + b] = thresholdsSq[b * Elements + a] = t * t;
    }
  }
  return thresholdsSq;
}

const cache = new WeakMap<ParticleSites, ParticleSiteBonds>();
const packedCache = new WeakMap<ParticleSites, ParticlePackedBonds>();

function run<T>(steps: Generator<undefined, T>): T {
  let step = steps.next();
  while (!step.done) step = steps.next();
  return step.value;
}

/** `run`, the event loop let go on about every `turnMs` */
async function runInTurns<T>(steps: Generator<undefined, T>, turnMs: number): Promise<T> {
  let since = now();
  for (;;) {
    const step = steps.next();
    if (step.done) return step.value;
    if (now() - since < turnMs) continue;
    await Scheduler.immediatePromise();
    since = now();
  }
}

/**
 * The bonds of `sites`, kept by them: their pack's, else pairs within the thresholds structures use where a file states none
 * (`getPairingThreshold`). None between hydrogens or of an element not known (a bead), and none of a coarse read
 * (`ParticleSites.stride`): its sites are not each other's neighbors
 */
export function getParticleSiteBonds(sites: ParticleSites): ParticleSiteBonds {
  let bonds = cache.get(sites);
  if (!bonds) cache.set(sites, (bonds = run(getBonds(sites))));
  return bonds;
}

/** `getParticleSiteBonds` found before it is asked, the event loop let go on about every `turnMs` */
export async function prepareParticleSiteBonds(sites: ParticleSites, turnMs = 15): Promise<void> {
  if (!cache.has(sites)) cache.set(sites, await runInTurns(getBonds(sites), turnMs));
}

/** The bonds of `sites` packed: their pack's as they are, else those found (`getParticleSiteBonds`), kept by them */
export function getParticlePackedSiteBonds(sites: ParticleSites): ParticlePackedBonds {
  if (sites.bonds) return sites.bonds;
  let bonds = packedCache.get(sites);
  if (!bonds) packedCache.set(sites, (bonds = run(findPackedBonds(sites))));
  return bonds;
}

/** `getParticlePackedSiteBonds` found before it is asked, in turns (`prepareParticleSiteBonds`) */
export async function prepareParticlePackedSiteBonds(sites: ParticleSites, turnMs = 15): Promise<void> {
  if (sites.bonds || packedCache.has(sites)) return;
  packedCache.set(sites, await runInTurns(findPackedBonds(sites), turnMs));
}

/** The bonds of `sites` no longer kept: found again where asked */
export function releaseParticleSiteBonds(sites: ParticleSites) {
  cache.delete(sites);
  packedCache.delete(sites);
}

/** the pairs found not kept: a tenth of them packed */
function* findPackedBonds(sites: ParticleSites) {
  return yield* packParticleBondsSteps(sites.count, cache.get(sites) ?? (yield* findBonds(sites)));
}

/** the bonds of `sites`: their pack's unpacked, else found */
function* getBonds(sites: ParticleSites): Generator<undefined, ParticleSiteBonds> {
  const { bonds, count } = sites;
  if (!bonds) return yield* findBonds(sites);
  const a = new Uint32Array(bonds.count);
  const b = new Uint32Array(bonds.count);
  const add = (i: number, site: number, other: number) => {
    a[i] = site;
    b[i] = other;
  };
  const step = ParticleBondBlockSites * 512;
  for (let s = 0; s < count; s += step) {
    forEachParticlePackedBond(count, bonds, add, s, Math.min(count, s + step));
    yield;
  }
  return { count: bonds.count, a, b };
}

const NoBonds: ParticleSiteBonds = { count: 0, a: new Uint32Array(0), b: new Uint32Array(0) };

/** how many sites are read between two steps */
const StepSites = 8192;

/** the bonds of `sites`, a step a few milliseconds */
function* findBonds(sites: ParticleSites): Generator<undefined, ParticleSiteBonds> {
  const { count } = sites;
  if (count < 2 || (sites.stride ?? 1) > 1 || !ParticleSites.hasElements(sites)) return NoBonds;

  const thresholds = getThresholdsSq();
  const positions = new Float32Array(count * 3);
  const elements = new Uint8Array(count);
  const min = [Infinity, Infinity, Infinity];
  const max = [-Infinity, -Infinity, -Infinity];
  const present = new Set<number>();
  const p = Vec3();
  for (let i = 0; i < count; ++i) {
    ParticleSites.getPosition(sites, i, p);
    for (let a = 0; a < 3; ++a) {
      const v = Math.fround(p[a]);
      positions[i * 3 + a] = v;
      if (v < min[a]) min[a] = v;
      if (v > max[a]) max[a] = v;
    }
    // past the table: not known
    const element = ParticleSites.getElement(sites, i);
    elements[i] = element < Elements ? element : 0;
    present.add(elements[i]);
    if (i % StepSites === StepSites - 1) yield;
  }

  // a grid of cells as wide as the longest bond of the elements present (a metal's twice a carbon's): a site's bonded
  // are in its cell and the next ones
  let longest = -1;
  for (const a of present) for (const b of present) longest = Math.max(longest, thresholds[a * Elements + b]);
  if (longest <= 0) return NoBonds;
  let cell = Math.sqrt(longest) * 1.0001;
  const getDim = (a: number) => Math.floor((max[a] - min[a]) / cell) + 1;
  // larger cells where the sites are far apart, not a grid of mostly empty ones
  while (getDim(0) * getDim(1) * getDim(2) > Math.max(4096, count * 8)) cell *= 1.26;
  const nx = getDim(0);
  const ny = getDim(1);
  const nz = getDim(2);
  const cellCount = nx * ny * nz;

  // the sites by cell (a counting sort), their data beside each other as the pairs read them
  const cellOf = new Int32Array(count);
  const starts = new Int32Array(cellCount + 1);
  for (let i = 0; i < count; ++i) {
    const x = Math.floor((positions[i * 3] - min[0]) / cell);
    const y = Math.floor((positions[i * 3 + 1] - min[1]) / cell);
    const z = Math.floor((positions[i * 3 + 2] - min[2]) / cell);
    const c = x + nx * (y + ny * z);
    cellOf[i] = c;
    starts[c + 1] += 1;
  }
  yield;
  for (let c = 0; c < cellCount; ++c) starts[c + 1] += starts[c];
  const next = starts.slice(0, cellCount);
  const order = new Uint32Array(count);
  const sorted = new Float32Array(count * 3);
  const sortedElements = new Uint8Array(count);
  for (let i = 0; i < count; ++i) {
    const k = next[cellOf[i]]++;
    order[k] = i;
    for (let a = 0; a < 3; ++a) sorted[k * 3 + a] = positions[i * 3 + a];
    sortedElements[k] = elements[i];
  }
  yield;

  let a = new Uint32Array(Math.ceil(count * 1.2) + 16);
  let b = new Uint32Array(a.length);
  let n = 0;
  // a function a row of cells: the hot loops not a generator's
  const findRow = (y: number, z: number) => {
    for (let x = 0; x < nx; ++x) {
      const c = x + nx * (y + ny * z);
      const start = starts[c];
      const end = starts[c + 1];
      if (start === end) continue;
      // the rows of three cells after this one's, half of the neighbors: each pair once
      for (let dz = 0; dz <= 1; ++dz) {
        for (let dy = dz === 0 ? 0 : -1; dy <= 1; ++dy) {
          if (y + dy < 0 || y + dy >= ny || z + dz >= nz) continue;
          const own = dz === 0 && dy === 0;
          const row = nx * (y + dy + ny * (z + dz));
          const from = starts[row + (own ? x : Math.max(0, x - 1))];
          const to = starts[row + Math.min(nx - 1, x + 1) + 1];
          for (let i = start; i < end; ++i) {
            const px = sorted[i * 3];
            const py = sorted[i * 3 + 1];
            const pz = sorted[i * 3 + 2];
            const e = sortedElements[i] * Elements;
            for (let j = own ? i + 1 : from; j < to; ++j) {
              const ux = sorted[j * 3] - px;
              const uy = sorted[j * 3 + 1] - py;
              const uz = sorted[j * 3 + 2] - pz;
              const d = ux * ux + uy * uy + uz * uz;
              // two at one place: no bond, as a structure's
              if (d > thresholds[e + sortedElements[j]] || d === 0) continue;
              if (n === a.length) {
                a = grow(a);
                b = grow(b);
              }
              a[n] = order[i];
              b[n] = order[j];
              n += 1;
            }
          }
        }
      }
    }
  };
  for (let z = 0; z < nz; ++z) {
    for (let y = 0; y < ny; ++y) {
      findRow(y, z);
      yield;
    }
  }
  return { count: n, a: a.slice(0, n), b: b.slice(0, n) };
}

function grow(array: Uint32Array) {
  const out = new Uint32Array(array.length * 2);
  out.set(array);
  return out;
}
