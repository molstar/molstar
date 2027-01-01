/**
 * Copyright (c) 2026 Mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Mat4, Vec3 } from '../linear-algebra.js';
import { PrincipalAxes } from '../linear-algebra/matrix/principal-axes.js';
import type { Axes3D } from './primitives/axes3d.js';

/** What a value encloses of a grid (`measureGridRegion`), in the space the grid is placed in */
export interface GridRegion {
  /** the points enclosed */
  readonly count: number;
  /** the half axes, from the points' mean on, of an octahedron along their principal axes that covers as much of a view */
  readonly octahedron: Axes3D;
  /** how far the points reach from their mean */
  readonly reach: number;
}

/**
 * Whether `value` encloses what is below it of `data`, not what is at or above it (a point `x`, `y`, `z` at
 * `dot((x, y, z), strides)`): the side with fewer of the points on the box's faces, what is around a thing being there.
 * With as many of both `otherwise`
 */
export function isGridRegionBelow(
  data: ArrayLike<number>,
  dim: ArrayLike<number>,
  strides: ArrayLike<number>,
  value: number,
  otherwise: boolean,
) {
  let above = 0;
  let below = 0;
  for (let k = 0; k < 3; ++k) {
    const [u, v] = [(k + 1) % 3, (k + 2) % 3];
    for (const side of [0, (dim[k] - 1) * strides[k]]) {
      for (let j = 0; j < dim[v]; ++j) {
        for (let i = 0, o = side + j * strides[v]; i < dim[u]; ++i, o += strides[u]) {
          if (data[o] >= value) above += 1;
          else if (data[o] < value) below += 1;
        }
      }
    }
  }
  return above === below ? otherwise : below < above;
}

/**
 * What `value` encloses of `data` (the points at or above it, or below it where `below`, as marching cubes have them; a
 * point `x`, `y`, `z` at `dot((x, y, z), strides)`), placed by `transform`: in one pass, the points summed a row of the
 * fastest axis at a time, the rows' ends kept. How much of a view they cover is the mean of what they cover along the
 * grid's three axes
 */
export function measureGridRegion(
  data: ArrayLike<number>,
  dim: ArrayLike<number>,
  strides: ArrayLike<number>,
  value: number,
  below: boolean,
  transform: Mat4,
): GridRegion {
  // the slowest axis first
  const [a, b, c] = [0, 1, 2].sort((i, j) => strides[j] - strides[i]);
  const [na, nb, nc] = [dim[a], dim[b], dim[c]];
  const alongA = new Uint8Array(nb * nc);
  const alongB = new Uint8Array(na * nc);
  /** per row its first and last enclosed point; the first past the last: none */
  const ends = new Int32Array(na * nb * 2);
  const sums = new Float64Array(3);
  // xx, xy, xz, yy, yz, zz of a, b, c
  const squares = new Float64Array(6);
  let count = 0;
  let rows = 0;
  for (let i = 0; i < na; ++i) {
    for (let j = 0; j < nb; ++j) {
      let n = 0;
      let sum = 0;
      let square = 0;
      let first = nc;
      let last = -1;
      for (let k = 0, o = i * strides[a] + j * strides[b], step = strides[c]; k < nc; ++k, o += step) {
        const v = data[o];
        if (below ? !(v < value) : !(v >= value)) continue;
        if (n === 0) first = k;
        last = k;
        n += 1;
        sum += k;
        square += k * k;
        alongA[j * nc + k] = 1;
        alongB[i * nc + k] = 1;
      }
      const e = (i * nb + j) * 2;
      ends[e] = first;
      ends[e + 1] = last;
      if (n === 0) continue;
      rows += 1;
      count += n;
      sums[0] += n * i;
      sums[1] += n * j;
      sums[2] += sum;
      squares[0] += n * i * i;
      squares[1] += n * i * j;
      squares[2] += i * sum;
      squares[3] += n * j * j;
      squares[4] += j * sum;
      squares[5] += square;
    }
  }
  if (count === 0) return EmptyRegion;

  // the grid's axes as they are placed
  const basis = [a, b, c].map((k) => Vec3.create(transform[k * 4], transform[k * 4 + 1], transform[k * 4 + 2]));
  const mean = Vec3.create(transform[12], transform[13], transform[14]);
  for (let k = 0; k < 3; ++k) Vec3.scaleAndAdd(mean, mean, basis[k], sums[k] / count);

  const moments = [
    [0, 1, 2],
    [1, 3, 4],
    [2, 4, 5],
  ].map((row, i) => row.map((s, j) => squares[s] - (sums[i] * sums[j]) / count + (i === j ? count / 12 : 0)));
  const covariance = [
    [0, 0],
    [0, 1],
    [0, 2],
    [1, 1],
    [1, 2],
    [2, 2],
  ].map(([u, v]) => {
    let sum = 0;
    for (let i = 0; i < 3; ++i) for (let j = 0; j < 3; ++j) sum += basis[i][u] * moments[i][j] * basis[j][v];
    return sum;
  });

  let covered = rows * getFace(basis[0], basis[1]);
  covered += countSet(alongA) * getFace(basis[1], basis[2]);
  covered += countSet(alongB) * getFace(basis[0], basis[2]);
  covered /= 3;

  const octahedron = PrincipalAxes.momentsAxesOfCovariance(mean, covariance, count);
  const { dirA, dirB, dirC } = octahedron;
  const abc = Vec3.magnitude(dirA) * Vec3.magnitude(dirB) * Vec3.magnitude(dirC);
  // the mean silhouette of a convex body is a quarter of its surface: √3 r² of a regular octahedron of half axis r
  const scale = abc > 0 ? Math.sqrt(covered / (Math.sqrt(3) * Math.cbrt(abc) ** 2)) : 1;
  for (const d of [dirA, dirB, dirC]) Vec3.scale(d, d, scale);

  // the farthest of a row is one of its ends
  let reach = 0;
  const p = Vec3();
  for (let i = 0; i < na; ++i) {
    for (let j = 0; j < nb; ++j) {
      const e = (i * nb + j) * 2;
      if (ends[e] > ends[e + 1]) continue;
      for (const k of [ends[e], ends[e + 1]]) {
        for (let x = 0; x < 3; ++x) {
          p[x] = transform[12 + x] - mean[x] + i * basis[0][x] + j * basis[1][x] + k * basis[2][x];
        }
        reach = Math.max(reach, Vec3.squaredMagnitude(p));
      }
    }
  }
  return { count, octahedron, reach: Math.sqrt(reach) };
}

const EmptyRegion: GridRegion = {
  count: 0,
  octahedron: { origin: Vec3(), dirA: Vec3(), dirB: Vec3(), dirC: Vec3() },
  reach: 0,
};

const _face = Vec3();
const getFace = (u: Vec3, v: Vec3) => Vec3.magnitude(Vec3.cross(_face, u, v));

function countSet(marks: Uint8Array) {
  let count = 0;
  for (let i = 0; i < marks.length; ++i) count += marks[i];
  return count;
}
