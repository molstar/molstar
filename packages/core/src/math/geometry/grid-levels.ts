/**
 * Copyright (c) 2026 Mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

/**
 * Coarser levels of a grid of values, and the value at which each encloses what covers as much on screen as at the
 * finest.
 *
 * A level has about half the points of the one before per axis and spans the same box: its first and last points are
 * the finest's (of a periodic grid: its period is). A point is the mean of the finer ones about it.
 *
 * What a value encloses at a level covers less than at the finest (peaks are averaged away), so each level has a value
 * of its own. The area is counted along lines of sight: the largest value along each, by value (`countGridArea`).
 */

type Numbers3 = ArrayLike<number>;

/** A level's points per axis, and how many of the data's a step between two of them is */
export interface GridLevel {
  readonly dim: readonly [nx: number, ny: number, nz: number];
  readonly step: readonly [x: number, y: number, z: number];
}

/** The cells the longest axis of a grid has at least at its coarsest level */
export const MinGridLevelCells = 8;

/** The points of an axis of `n` a level coarser */
export function getCoarserPoints(n: number, periodic: boolean) {
  if (periodic) return n < 2 ? n : Math.ceil(n / 2);
  return n < 3 ? n : Math.ceil((n - 1) / 2) + 1;
}

/** The points of an axis of `n` a step between two of a level of `m` is: the box, or the period, the same */
export function getGridLevelStep(n: number, m: number, periodic: boolean) {
  if (n === m) return 1;
  return periodic ? n / m : (n - 1) / (m - 1);
}

/** The levels of a grid of `dim` points, the finest (its own) first, to `minCells` cells of its longest axis at least */
export function getGridLevels(dim: Numbers3, periodic: boolean, minCells = MinGridLevelCells): GridLevel[] {
  const first: [number, number, number] = [dim[0], dim[1], dim[2]];
  const levels: GridLevel[] = [{ dim: first, step: [1, 1, 1] }];
  for (;;) {
    const { dim: n, step } = levels[levels.length - 1];
    const next = n.map((v) => getCoarserPoints(v, periodic)) as [number, number, number];
    const cells = Math.max(...next) - (periodic ? 0 : 1);
    if (cells < minCells || next.every((v, k) => v === n[k])) return levels;
    levels.push({
      dim: next,
      step: next.map((m, k) => step[k] * getGridLevelStep(n[k], m, periodic)) as [number, number, number],
    });
  }
}

/**
 * How much of each of `n` points along an axis is in point `i` of `m` a level coarser: `count` from `first` on (around
 * the period: past `n`), their sum 1. A fine point is a cell about it, a coarse one the mean of a step about it, less
 * past the ends
 */
export function getCoarserWeights(i: number, n: number, m: number, periodic: boolean) {
  const step = getGridLevelStep(n, m, periodic);
  const half = step / 2;
  let from = i * step - half;
  let to = i * step + half;
  if (!periodic) {
    from = Math.max(from, -0.5);
    to = Math.min(to, n - 0.5);
  }
  const first = Math.floor(from + 0.5);
  const last = Math.max(first, Math.ceil(to + 0.5) - 1);
  const weights: number[] = [];
  for (let j = first; j <= last; ++j) {
    weights.push((Math.min(to, j + 0.5) - Math.max(from, j - 0.5)) / (to - from));
  }
  return { first, weights };
}

/** The next coarser level of `data` (a point `x`, `y`, `z` at `dot((x, y, z), strides)`), x fastest */
export function createCoarserGrid(
  data: ArrayLike<number>,
  dim: Numbers3,
  strides: Numbers3,
  coarser: Numbers3,
  periodic: boolean,
): Float32Array {
  let source = data;
  let n = [dim[0], dim[1], dim[2]];
  let stride = [strides[0], strides[1], strides[2]];
  // an axis at a time, the slowest first: its rows are added up whole
  for (const k of [2, 1, 0]) {
    const m = [...n];
    m[k] = coarser[k];
    const out = new Float32Array(m[0] * m[1] * m[2]);
    const to = [1, m[0], m[0] * m[1]];
    const [a, b] = k === 2 ? [0, 1] : k === 1 ? [0, 2] : [1, 2];
    for (let i = 0; i < m[k]; ++i) {
      const { first, weights } = getCoarserWeights(i, n[k], m[k], periodic);
      for (let w = 0; w < weights.length; ++w) {
        const weight = weights[w];
        const at = (((first + w) % n[k]) + n[k]) % n[k];
        for (let v = 0; v < m[b]; ++v) {
          let s = at * stride[k] + v * stride[b];
          let t = i * to[k] + v * to[b];
          for (let u = 0; u < m[a]; ++u, s += stride[a], t += to[a]) out[t] += weight * source[s];
        }
      }
    }
    source = out;
    n = m;
    stride = to;
  }
  return source as Float32Array;
}

/** The lines of sight counted: as many squared along each axis */
export const GridAreaLines = 128;
/** The depths counted: the whole box, and slabs of it each half as deep as the ones before */
export const GridAreaDepths = 6;
/** The values told apart, a depth: finer the nearer to the mean, half below it, half above */
export const GridAreaBins = 8192;
/** The bins' scale: values as `asinh` of their distance from the mean, in this part of a standard deviation */
const BinUnit = 1e-3;
/** `asinh` at the last bin: 10⁷ standard deviations */
const BinRange = 24;
/** Bins a unit of `asinh` */
export const GridAreaBinScale = GridAreaBins / 2 / BinRange;

/** The values lines are counted by: their mean and standard deviation, and which side of the mean is enclosed */
export interface GridAreaRange {
  readonly mean: number;
  readonly sigma: number;
  /** what an isosurface encloses: the values above it, or below (`true`: a negative one's) */
  readonly below: boolean;
}

/** What `getAreaBin` takes a value times, its distance from the mean on the enclosed side */
export function getGridAreaScale({ sigma, below }: GridAreaRange) {
  return (below ? -1 : 1) / (Math.max(sigma, 1e-30) * BinUnit);
}

/** Where among the bins a value is whose distance from the mean is `x` (`getGridAreaScale`), not rounded */
function getBin(x: number) {
  // `asinh`, of numbers alone: a call of `Math.asinh` was most of a count
  const a = x < 0 ? -x : x;
  const t = Math.log(a + Math.sqrt(a * a + 1)) * GridAreaBinScale;
  const bin = GridAreaBins / 2 + (x < 0 ? -t : t);
  return bin < 0 ? 0 : bin > GridAreaBins ? GridAreaBins : bin;
}
const getAreaBin = (value: number, range: GridAreaRange) => getBin((value - range.mean) * getGridAreaScale(range));

function getAreaValue(bin: number, range: GridAreaRange) {
  return range.mean + Math.sinh(((2 * bin) / GridAreaBins - 1) * BinRange) / getGridAreaScale(range);
}

/** Where line `i`, `j` crosses the box, of 0 to 1 per axis: spread evenly, no two lines of a row or column in step */
function getLinePlace(i: number, j: number) {
  const offset = j * 0.6180339887498949;
  return (i + offset - Math.floor(offset)) / GridAreaLines;
}

/**
 * The largest value along each line of sight, by value: per depth (`GridAreaDepths`: the whole box, its halves, ...)
 * `GridAreaBins` counts of the slabs whose largest value is within the bin. `GridAreaLines`² lines along each axis at
 * places between the level's points, the values linear between them: at the same places at every level, not at the
 * same points, so nothing of a level is resampled
 */
export function countGridArea(
  data: ArrayLike<number>,
  dim: Numbers3,
  strides: Numbers3,
  periodic: boolean,
  range: GridAreaRange,
): Uint32Array {
  const counts = new Uint32Array(GridAreaDepths * GridAreaBins);
  const lines = GridAreaLines ** 2;
  const slabs = 1 << (GridAreaDepths - 1);
  const scale = getGridAreaScale(range);
  const sign = range.below ? -1 : 1;
  const mean = sign * range.mean;
  const size = Math.abs(scale);
  // per line the largest value of each slab as deep as the last depth's
  const largest = new Float32Array(lines * slabs);
  const corners = [0, 1, 2, 3].map(() => new Int32Array(lines));
  const weights = [0, 1, 2, 3].map(() => new Float32Array(lines));
  let plane = new Float32Array(lines);
  let next = new Float32Array(lines);
  for (let k = 0; k < 3; ++k) {
    const p = (k + 1) % 3;
    const q = (k + 2) % 3;
    const cells = (a: number) => (periodic ? dim[a] : dim[a] - 1);
    for (let l = 0; l < lines; ++l) {
      const i = l % GridAreaLines;
      const j = Math.floor(l / GridAreaLines);
      const x = getLinePlace(i, j) * cells(p);
      const y = getLinePlace(j, i) * cells(q);
      const x0 = Math.floor(x);
      const y0 = Math.floor(y);
      const x1 = Math.min(x0 + 1, cells(p)) % dim[p];
      const y1 = Math.min(y0 + 1, cells(q)) % dim[q];
      const u = x - x0;
      const v = y - y0;
      corners[0][l] = x0 * strides[p] + y0 * strides[q];
      corners[1][l] = x1 * strides[p] + y0 * strides[q];
      corners[2][l] = x0 * strides[p] + y1 * strides[q];
      corners[3][l] = x1 * strides[p] + y1 * strides[q];
      weights[0][l] = sign * (1 - u) * (1 - v);
      weights[1][l] = sign * u * (1 - v);
      weights[2][l] = sign * (1 - u) * v;
      weights[3][l] = sign * u * v;
    }
    const depth = cells(k);
    const read = (at: number, out: Float32Array) => readLines(data, (at % dim[k]) * strides[k], corners, weights, out);
    read(0, plane);
    if (depth > 0) read(1, next);
    let at = 0;
    for (let s = 0; s < slabs; ++s) {
      const from = s * lines;
      const start = (s * depth) / slabs;
      const end = ((s + 1) * depth) / slabs;
      while (at + 1 <= start && at + 1 < depth) advance();
      mixLines(plane, next, start - at, largest, from, true);
      while (at + 1 < end) {
        advance();
        mixLines(plane, next, 0, largest, from, false);
      }
      mixLines(plane, next, depth > 0 ? end - at : 0, largest, from, false);
    }
    function advance() {
      [plane, next] = [next, plane];
      at += 1;
      read(at + 1, next);
    }
    // a depth's slabs from the next one's, two each
    for (let d = GridAreaDepths - 1; d >= 0; --d) {
      const n = lines << d;
      const of = d * GridAreaBins;
      for (let i = 0; i < n; ++i) {
        const bin = getBin((largest[i] - mean) * size) | 0;
        counts[of + (bin < GridAreaBins ? bin : GridAreaBins - 1)] += 1;
      }
      for (let s = 0; s < 1 << d; s += 2) {
        const a = s * lines;
        const to = (s / 2) * lines;
        for (let l = 0; l < lines && d > 0; ++l) {
          const u = largest[a + l];
          const v = largest[a + lines + l];
          largest[to + l] = u > v ? u : v;
        }
      }
    }
  }
  return counts;
}

/** The values of lines (four `corners` each, by `weights`) in the plane of points at `offset` */
function readLines(
  data: ArrayLike<number>,
  offset: number,
  [c0, c1, c2, c3]: Int32Array[],
  [w0, w1, w2, w3]: Float32Array[],
  out: Float32Array,
) {
  for (let l = 0; l < out.length; ++l) {
    out[l] =
      data[c0[l] + offset] * w0[l] +
      data[c1[l] + offset] * w1[l] +
      data[c2[l] + offset] * w2[l] +
      data[c3[l] + offset] * w3[l];
  }
}

/** The values between two planes of lines at `w` into the largest from `at` on, the `first` or larger than those */
function mixLines(a: Float32Array, b: Float32Array, w: number, largest: Float32Array, at: number, first: boolean) {
  for (let l = 0; l < a.length; ++l) {
    const v = a[l] + (b[l] - a[l]) * w;
    if (first || v > largest[at + l]) largest[at + l] = v;
  }
}

/** How much of the lines of sight, in slabs of depth `depth`, what `value` encloses covers: 0 to 1 */
export function getGridArea(counts: Uint32Array, depth: number, value: number, range: GridAreaRange) {
  const bin = getAreaBin(value, range);
  const first = Math.floor(bin);
  const of = depth * GridAreaBins;
  let count = first < GridAreaBins ? counts[of + first] * (1 - (bin - first)) : 0;
  for (let b = first + 1; b < GridAreaBins; ++b) count += counts[of + b];
  return count / (3 * GridAreaLines ** 2 * (1 << depth));
}

/** The value that encloses what covers `area` of the lines (`getGridArea`); undefined where nothing covers any */
function getAreaIsoValue(counts: Uint32Array, depth: number, area: number, range: GridAreaRange) {
  const of = depth * GridAreaBins;
  let count = area * 3 * GridAreaLines ** 2 * (1 << depth);
  if (!(count > 0)) return undefined;
  for (let b = GridAreaBins - 1; b >= 0; --b) {
    const n = counts[of + b];
    if (n > 0 && count <= n) return getAreaValue(b + 1 - count / n, range);
    count -= n;
  }
  return undefined;
}

/**
 * The value at which a level of the counts `counts` covers what `value` covers at the finest (its counts `finest`), in
 * slabs as deep as leave half of the lines free there: where nearly all are covered (a crystal) they tell little.
 * Undefined where no line meets what `value` encloses, unless it is known to enclose something (`isEnclosing`: too small
 * for the lines, a point of a large grid), which then covers one line
 */
export function getGridLevelIsoValue(
  finest: Uint32Array,
  counts: Uint32Array,
  value: number,
  range: GridAreaRange,
  isEnclosing = false,
) {
  let depth = 0;
  let area = getGridArea(finest, 0, value, range);
  if (isEnclosing) area = Math.max(area, 1 / (3 * GridAreaLines ** 2));
  while (area > 0.5 && depth < GridAreaDepths - 1) area = getGridArea(finest, ++depth, value, range);
  return getAreaIsoValue(counts, depth, area, range);
}
