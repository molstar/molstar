/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Vec3 } from '@molstar/core/math/linear-algebra';
import { pcgHash } from '@molstar/core/data/util/hash-functions';

/**
 * The dimension of a layout of items (1 a fiber, 2 a sheet, 3 compact; between where the data are): estimated from a
 * sample of the items' positions. What the levels of detail's sphere strides are by (`@molstar/graphics`'
 * `getDimensionStrides`, its `levels-of-detail.md` §7); a target's sites carry it (`ParticleSites.dimension`)
 */

/** A compact layout's dimension, and the most a layout has */
export const LayoutCompactDimension = 3;

/** `d` within [1, 3], compact where not a number */
export function clampLayoutDimension(d: number) {
  return Number.isFinite(d) ? Math.min(LayoutCompactDimension, Math.max(1, d)) : LayoutCompactDimension;
}

/** The items sampled at most: the estimate's cost bounded whatever the count (a pass of the queries over them) */
export const DimensionSampleSize = 8192;
/** The items of the sample whose neighbours are counted, picked by a hash: anywhere in the layout, not about a centre */
export const DimensionQueryCount = 48;
/** Fewer items than this: compact (too few to tell a layout by) */
export const DimensionMinCount = 1000;
/** The least queries a radius is counted by: one fewer is noise */
const DimensionMinQueries = 8;
/** The least radii a slope is fitted to: fewer span a cluster's own size, not the layout's */
const DimensionMinRadii = 4;
/** The radii the neighbours are counted at, from `DimensionNearSpacings` to `DimensionFarSpacings` spacings */
const DimensionRadii = 8;
const DimensionNearSpacings = 4;
const DimensionFarSpacings = 16;
/**
 * The most a fit's residual may be (the root mean square of the log counts off the line): a layout whose counts bend
 * (clusters with voids between, a rod thick at the near radii) has no one dimension, read as compact
 */
export const DimensionMaxResidual = 0.06;
/** An estimate this near a whole dimension is that one */
const DimensionWholeSnap = 0.1;

/** The steps of squared distances the radii are looked up by: several between the nearest two */
const RadiusSteps = 1024;

/** The `r`-th of the radii from `near` to `far`, evenly apart by their logs */
function getRadius(near: number, far: number, r: number) {
  return near * Math.pow(far / near, r / (DimensionRadii - 1));
}

/** The most cells along an axis of the sample's box the sample is sorted into: fewer for a small one, some items each */
const MaxSampleCells = 16;
const ItemsPerCell = 4;
const scratchStarts = new Int32Array(MaxSampleCells ** 3 + 1);
let scratchSorted = new Float64Array(0);
let scratchCell = new Uint16Array(0);

/** `xyz` (`n` items) in the order of their cells (`cells` an axis of a cube of `extent` from `min`, x fastest) */
function sortIntoCells(xyz: Float64Array, n: number, min: ArrayLike<number>, extent: number) {
  if (scratchSorted.length < n * 3) {
    scratchSorted = new Float64Array(DimensionSampleSize * 3);
    scratchCell = new Uint16Array(DimensionSampleSize);
  }
  const cells = Math.max(1, Math.min(MaxSampleCells, Math.round(Math.cbrt(n / ItemsPerCell))));
  const size = extent > 0 ? extent / cells : 1;
  const sorted = scratchSorted;
  // each cell's first, and the end of the last
  const starts = scratchStarts.fill(0);
  for (let k = 0; k < n; ++k) {
    const x = cellAt(xyz[k * 3] - min[0], size, cells);
    const y = cellAt(xyz[k * 3 + 1] - min[1], size, cells);
    const c = (cellAt(xyz[k * 3 + 2] - min[2], size, cells) * cells + y) * cells + x;
    scratchCell[k] = c;
    starts[c] += 1;
  }
  for (let c = 0, first = 0; c <= cells ** 3; ++c) {
    first += starts[c];
    starts[c] = first;
  }
  // each cell filled from its end: its start in the end
  for (let k = n - 1; k >= 0; --k) {
    const o = --starts[scratchCell[k]] * 3;
    sorted[o] = xyz[k * 3];
    sorted[o + 1] = xyz[k * 3 + 1];
    sorted[o + 2] = xyz[k * 3 + 2];
  }
  return { sorted, starts, cells, size };
}

function cellAt(d: number, size: number, cells: number) {
  const c = Math.floor(d / size);
  return c < 0 ? 0 : c >= cells ? cells - 1 : c;
}

/** The distance along an axis from `d` (from its least) to the `c`-th cell, 0 within it */
function cellGap(d: number, c: number, size: number) {
  return Math.max(0, c * size - d, d - (c + 1) * size);
}

let scratchXyz = new Float64Array(0);
let scratchWithin = new Float32Array(0);

/**
 * The dimension of the layout of `count` items at the positions `getPosition` gives: the slope of the log of the mean
 * count of neighbours against the log of the radius, over radii from a few spacings (the sample's median nearest
 * neighbour's distance) to `DimensionFarSpacings` of them or a quarter of the sample's box, clamped to
 * [1, 3]. A radius is counted about the queries whose ball it is within the box on each axis the box is thicker than
 * the ball (an item at an edge counts fewer: the slope lower; on a thin axis the ball spans the layout whole), by at
 * least `DimensionMinQueries`; a whole dimension within `DimensionWholeSnap` of one, else to a tenth. Compact where too
 * few items, too few radii or a fit off its line (`DimensionMaxResidual`). The sample's items and the queries picked by
 * a hash, independently: every n-th item of a lattice is a line or a sheet of it, and a sample stratified by the items'
 * order has fewer close pairs (a slope too high); the same every call
 */
export function estimateLayoutDimension(count: number, getPosition: (index: number, out: Vec3) => Vec3): number {
  if (count < DimensionMinCount) return LayoutCompactDimension;
  const n = Math.min(count, DimensionSampleSize);
  if (scratchXyz.length < n * 3) scratchXyz = new Float64Array(DimensionSampleSize * 3);
  const xyz = scratchXyz;
  const p = Vec3();
  const min = [Infinity, Infinity, Infinity];
  const max = [-Infinity, -Infinity, -Infinity];
  for (let k = 0; k < n; ++k) {
    const i = n === count ? k : Math.min(count - 1, Math.floor((pcgHash(k) / 0x1_0000_0000) * count));
    getPosition(i, p);
    for (let a = 0; a < 3; ++a) {
      xyz[k * 3 + a] = p[a];
      if (p[a] < min[a]) min[a] = p[a];
      if (p[a] > max[a]) max[a] = p[a];
    }
  }
  const extent = Math.max(max[0] - min[0], max[1] - min[1], max[2] - min[2]);

  // one pass of the queries: the nearest neighbour's distance (the spacing, their median) and the squared distances
  // within the farthest radius any spacing allows, kept for the counts
  const q = Math.min(DimensionQueryCount, n);
  const queries = new Int32Array(q);
  for (let a = 0; a < q; ++a) queries[a] = pcgHash(a + 0x9e3779b9) % n;
  const bound = extent / 4;
  const bound2 = bound * bound;
  if (scratchWithin.length < q * n + 1) scratchWithin = new Float32Array(DimensionQueryCount * DimensionSampleSize + 1);
  const within = scratchWithin;
  const ends = new Int32Array(q);
  const nearest = new Float64Array(q);
  // only the cells a query's ball reaches: about an eighth of a compact sample
  const { sorted, starts, cells, size } = sortIntoCells(xyz, n, min, extent);
  // a hair more than the ball: a cell's distance is rounded apart from its items'
  const reach = bound * (1 + 1e-9);
  let w = 0;
  for (let a = 0; a < q; ++a) {
    const self = queries[a];
    const x = xyz[self * 3];
    const y = xyz[self * 3 + 1];
    const z = xyz[self * 3 + 2];
    let nn = Infinity;
    // from the cells' corner
    const ux = x - min[0];
    const uy = y - min[1];
    const uz = z - min[2];
    for (let cz = cellAt(uz - reach, size, cells), czl = cellAt(uz + reach, size, cells); cz <= czl; ++cz) {
      const gz = cellGap(uz, cz, size);
      for (let cy = cellAt(uy - reach, size, cells), cyl = cellAt(uy + reach, size, cells); cy <= cyl; ++cy) {
        const gy = cellGap(uy, cy, size);
        const half2 = reach * reach - gz * gz - gy * gy;
        if (half2 < 0) continue;
        // what the ball reaches of the row, its cells' items one after another
        const half = Math.sqrt(half2);
        const row = (cz * cells + cy) * cells;
        const first = starts[row + cellAt(ux - half, size, cells)];
        const end = starts[row + cellAt(ux + half, size, cells) + 1];
        for (let o = first * 3, ol = end * 3; o < ol; o += 3) {
          const dx = sorted[o] - x;
          const dy = sorted[o + 1] - y;
          const dz = sorted[o + 2] - z;
          const d2 = dx * dx + dy * dy + dz * dz;
          // 0: itself, or the same item drawn twice (a sample with repeats): no neighbour
          if (d2 === 0) continue;
          if (d2 < nn) nn = d2;
          // kept where within, with no branch on it: one of two is, at random
          within[w] = d2;
          w += Number(d2 <= bound2);
        }
      }
    }
    nearest[a] = nn <= bound2 ? nn : Infinity;
    ends[a] = w;
  }
  nearest.sort();
  const spacing = Math.sqrt(nearest[q >> 1]);
  const near = DimensionNearSpacings * spacing;
  const far = Math.min(bound, DimensionFarSpacings * spacing);
  if (!(spacing > 0) || !(far > 2 * near)) return LayoutCompactDimension;

  // per query its distances within each radius and not the one before, in one pass over them: most are beyond the
  // farthest, and a pass a radius was most of the time (a list estimates thousands of targets as it loads)
  const radii2 = new Float64Array(DimensionRadii);
  for (let r = 0; r < DimensionRadii; ++r) {
    const radius = getRadius(near, far, r);
    radii2[r] = radius * radius;
  }
  const farthest2 = radii2[DimensionRadii - 1];
  // by a distance's step, the first radius its least is within: the distance within that one or the next (the radii
  // further apart than a step), looked up, as a search's branches are as random as the distances
  const toStep = RadiusSteps / farthest2;
  const firstRadius = new Uint8Array(RadiusSteps + 1);
  for (let k = 0, r = 0; k <= RadiusSteps; ++k) {
    while (r < DimensionRadii - 1 && k / toStep > radii2[r]) ++r;
    firstRadius[k] = r;
  }
  const counts = new Int32Array(q * DimensionRadii);
  for (let a = 0; a < q; ++a) {
    const o = a * DimensionRadii;
    for (let i = a === 0 ? 0 : ends[a - 1], il = ends[a]; i < il; ++i) {
      const d2 = within[i];
      if (d2 > farthest2) continue;
      const r = firstRadius[Math.floor(d2 * toStep)];
      counts[o + r + Number(d2 > radii2[r])] += 1;
    }
    for (let r = 1; r < DimensionRadii; ++r) counts[o + r] += counts[o + r - 1];
  }

  // per radius the mean count of the queries whose ball is within the box on its thick axes
  let sx = 0;
  let sy = 0;
  let sxx = 0;
  let sxy = 0;
  let m = 0;
  const xs = new Float64Array(DimensionRadii);
  const ys = new Float64Array(DimensionRadii);
  for (let r = 0; r < DimensionRadii; ++r) {
    const radius = getRadius(near, far, r);
    let total = 0;
    let used = 0;
    for (let a = 0; a < q; ++a) {
      const o = queries[a] * 3;
      let inside = true;
      for (let c = 0; c < 3 && inside; ++c) {
        if (max[c] - min[c] < 2 * radius) continue;
        inside = xyz[o + c] - min[c] >= radius && max[c] - xyz[o + c] >= radius;
      }
      if (!inside) continue;
      used += 1;
      total += counts[a * DimensionRadii + r];
    }
    if (used < DimensionMinQueries || !(total > 0)) continue;
    const x = Math.log(radius);
    const y = Math.log(total / used);
    xs[m] = x;
    ys[m] = y;
    sx += x;
    sy += y;
    sxx += x * x;
    sxy += x * y;
    ++m;
  }
  if (m < DimensionMinRadii) return LayoutCompactDimension;
  const slope = (m * sxy - sx * sy) / (m * sxx - sx * sx);
  const intercept = (sy - slope * sx) / m;
  let residual = 0;
  for (let r = 0; r < m; ++r) residual += (ys[r] - intercept - slope * xs[r]) ** 2;
  if (Math.sqrt(residual / m) > DimensionMaxResidual) return LayoutCompactDimension;
  // a whole dimension within `DimensionWholeSnap` of one (a lattice sheet's 2.08: its rings' counts, a sample's noise),
  // else to a tenth: an estimate a little off gives its strides, not a neighbour's rounding of them
  const whole = Math.round(slope);
  return clampLayoutDimension(Math.abs(slope - whole) <= DimensionWholeSnap ? whole : Math.round(slope * 10) / 10);
}
