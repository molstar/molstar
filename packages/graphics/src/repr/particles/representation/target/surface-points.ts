/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { Axes3D } from '@molstar/core/math/geometry';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { PrincipalAxes } from '@molstar/core/math/linear-algebra/matrix/principal-axes';
import { ParticleSites } from '@molstar/model/model/particles/particle-list';
import type { Structure } from '@molstar/model/model/structure';

/** A target's points (its atoms or sites): what its far octahedra are of */
export interface SurfacePoints {
  readonly count: number;
  position(i: number, out: Vec3): Vec3;
  radius(i: number): number;
  /** what they are of (a structure, sites): their measures are kept by it (`measureSurfacePoints`) */
  readonly of?: object;
  /** the same as a pack holds them, read in place */
  readonly packed?: PointData;
  /** of what has no points of its own to read (what a volume's isosurface encloses): measured by who gives it */
  readonly region?: SurfaceRegion;
}

/** What stands for points not read: their octahedron as it is drawn, how far they reach from its center */
export interface SurfaceRegion {
  readonly octahedron: Axes3D;
  readonly reach: number;
}

/** Points as numbers: x, y, z and an index of `radii` (its bits of `mask`) each, a position `origin + q * scale` */
interface PointData {
  readonly data: Int16Array | Float64Array;
  readonly origin: ArrayLike<number>;
  readonly scale: number;
  readonly radii: ArrayLike<number>;
  readonly mask: number;
}

/** `count` of them, every `step`-th of the data */
interface PointSample extends PointData {
  readonly count: number;
  readonly step: number;
}

/** `structure`'s atoms as points, an atom's radius about (its surface's volume sets the octahedra's size) */
export function getStructureSurfacePoints(structure: Structure): SurfacePoints {
  const units: { unit: Structure['units'][0]; start: number }[] = [];
  let start = 0;
  for (const unit of structure.units) {
    units.push({ unit, start });
    start += unit.elements.length;
  }
  let at = 0;
  return {
    count: start,
    position(i, out) {
      // the points are read in order: the unit before's or the next
      if (i < units[at].start) at = 0;
      while (at < units.length - 1 && i >= units[at + 1].start) at += 1;
      const { unit, start } = units[at];
      return unit.conformation.position(unit.elements[i - start], out);
    },
    radius: () => 1.7,
    of: structure,
  };
}

/** `sites` as points */
export function getSitesSurfacePoints(sites: ParticleSites): SurfacePoints {
  const q = sites.quantized;
  return {
    count: sites.count,
    position: (i, out) => ParticleSites.getPosition(sites, i, out),
    radius: (i) => ParticleSites.getRadius(sites, i),
    of: sites,
    packed: q && { data: q.data, origin: q.origin, scale: q.scale, radii: q.typeRadii, mask: 0xffff },
  };
}

/** What a target's octahedron, its far start and its grids are by */
export interface SurfacePointMeasures {
  readonly mean: Vec3;
  readonly min: Vec3;
  readonly max: Vec3;
  /** the sum of the radii, of their cubes, the largest */
  readonly radii: number;
  readonly cubes: number;
  readonly maxRadius: number;
  /** how far the points' spheres reach from `mean` */
  readonly reach: number;
  /** the box of their principal axes; none of fewer than three */
  readonly boxAxes: Axes3D | undefined;
}

const measures = new WeakMap<object, SurfacePointMeasures>();

/** The measures of `points`, kept by what they are of: a list asks for them several times a target */
export function measureSurfacePoints(points: SurfacePoints): SurfacePointMeasures {
  if (points.region) return measureRegion(points.region);
  const kept = points.of && measures.get(points.of);
  if (kept) return kept;
  const measured = measurePoints(getPointData(points));
  if (points.of) measures.set(points.of, measured);
  return measured;
}

function measureRegion({ octahedron, reach }: SurfaceRegion): SurfacePointMeasures {
  const mean = octahedron.origin;
  const r = Vec3.create(reach, reach, reach);
  const [min, max] = [Vec3.sub(Vec3(), mean, r), Vec3.add(Vec3(), mean, r)];
  return { mean, min, max, radii: 0, cubes: 0, maxRadius: 0, reach, boxAxes: octahedron };
}

/** The measures of every `step`-th of `points` */
export function measureSurfacePointSample(points: SurfacePoints, step: number) {
  return step <= 1 ? measureSurfacePoints(points) : measurePoints(getPointData(points, step));
}

/**
 * The points whose surroundings a fill is taken of at most, the points looked at about each, and at most how many one
 * looked at stands for: of a target of a million, one of hundreds would find no neighbor of a compact one
 */
const FillQueries = 16;
const FillPoints = 512;
const FillMaxStep = 32;

/** A surface's radius about a point: of `uniform`, else the point's by `scale`, and `offset` */
export interface SurfaceRadius {
  readonly uniform?: number;
  readonly scale: number;
  readonly offset: number;
}

/**
 * How full the surroundings of one of some points are within a distance, by an offset of the radii: the cubic's
 * coefficients, from the constant on (`getFill`)
 */
export type SurfacePointsFill = readonly [number, number, number, number];

/** The share of the surroundings filled, the radii out by `offset` */
export function getFill(fill: SurfacePointsFill, offset = 0) {
  return fill[0] + offset * (fill[1] + offset * (fill[2] + offset * fill[3]));
}

/**
 * How full the surroundings of one of `points` are, within each of `distances` (ascending): the volume of the spheres
 * there (by `radius`), its own too, over the ball's, the mean of some of the points. About 1 in a compact target, half
 * that at its side
 */
export function getSurfacePointsFill(
  points: SurfacePoints,
  distances: readonly number[],
  radius: SurfaceRadius = { scale: 1, offset: 0 },
): SurfacePointsFill[] {
  const step = Math.min(FillMaxStep, Math.max(1, Math.ceil(points.count / FillPoints)));
  const { data, scale, radii, mask, count, step: every } = getPointData(points, step);
  const sums = distances.map(() => [0, 0, 0, 0] as [number, number, number, number]);
  if (count === 0) return sums;
  const stride = 4 * every;
  const squares = distances.map((d) => (d / scale) ** 2);
  const last = squares[squares.length - 1];
  const queries = Math.min(count, FillQueries);
  for (let q = 0; q < queries; ++q) {
    const i = Math.floor(((q + 0.5) * count) / queries);
    const o = i * stride;
    for (let j = 0; j < count; ++j) {
      const p = j * stride;
      const x = data[p] - data[o];
      const y = data[p + 1] - data[o + 1];
      const z = data[p + 2] - data[o + 2];
      const d = x * x + y * y + z * z;
      if (d > last) continue;
      const r = Math.max(0, (radius.uniform ?? radii[data[p + 3] & mask] * radius.scale) + radius.offset);
      // a point looked at for `step` of them, the one in the middle for itself
      const weight = j === i ? 1 : step;
      for (let k = squares.length - 1; k >= 0 && d <= squares[k]; --k) {
        const sum = sums[k];
        sum[0] += weight * r * r * r;
        sum[1] += weight * 3 * r * r;
        sum[2] += weight * 3 * r;
        sum[3] += weight;
      }
    }
  }
  distances.forEach((d, k) => {
    for (let c = 0; c < 4; ++c) sums[k][c] /= queries * d ** 3;
  });
  return sums;
}

/** How far the spheres of `points` reach from `center` */
export function getSurfacePointsReach(points: SurfacePoints, center: Vec3) {
  if (points.region) return points.region.reach + Vec3.distance(center, points.region.octahedron.origin);
  const { data, origin, scale, radii, mask } = getPointData(points);
  const cx = center[0] - origin[0];
  const cy = center[1] - origin[1];
  const cz = center[2] - origin[2];
  let reach = 0;
  for (let o = 0, ol = points.count * 4; o < ol; o += 4) {
    const x = data[o] * scale - cx;
    const y = data[o + 1] * scale - cy;
    const z = data[o + 2] * scale - cz;
    const d = Math.sqrt(x * x + y * y + z * z) + radii[data[o + 3] & mask];
    if (d > reach) reach = d;
  }
  return reach;
}

/** `points` as a pack has them, else every `step`-th read into arrays */
function getPointData(points: SurfacePoints, step = 1): PointSample {
  const count = Math.ceil(points.count / step);
  if (points.packed) return { ...points.packed, count, step };
  const data = new Float64Array(count * 4);
  const radii = new Float64Array(count);
  const p = Vec3();
  for (let i = 0; i < count; ++i) {
    points.position(i * step, p);
    data[4 * i] = p[0];
    data[4 * i + 1] = p[1];
    data[4 * i + 2] = p[2];
    data[4 * i + 3] = i;
    radii[i] = points.radius(i * step);
  }
  return { data, origin: [0, 0, 0], scale: 1, radii, mask: -1, count, step: 1 };
}

/**
 * Two passes over plain numbers, no call a point (the yeast cell: 15.7 M sites at load): the sums, then the box along
 * the axes they give and the reach. The moments from the first point, not the mean: one pass less, and precise far from
 * the origin
 */
function measurePoints({ data, origin, scale, radii, mask, count: n, step }: PointSample): SurfacePointMeasures {
  const stride = 4 * step;
  const end = n * stride;
  const mean = Vec3();
  const min = Vec3();
  const max = Vec3();
  if (n === 0) return { mean, min, max, radii: 0, cubes: 0, maxRadius: 0, reach: 0, boxAxes: undefined };

  const [x0, y0, z0] = data;
  let sx = 0;
  let sy = 0;
  let sz = 0;
  let xx = 0;
  let xy = 0;
  let xz = 0;
  let yy = 0;
  let yz = 0;
  let zz = 0;
  let minX = 0;
  let minY = 0;
  let minZ = 0;
  let maxX = 0;
  let maxY = 0;
  let maxZ = 0;
  let sumRadii = 0;
  let cubes = 0;
  let maxRadius = 0;
  for (let o = 0; o < end; o += stride) {
    const x = data[o] - x0;
    const y = data[o + 1] - y0;
    const z = data[o + 2] - z0;
    const r = radii[data[o + 3] & mask];
    sx += x;
    sy += y;
    sz += z;
    xx += x * x;
    xy += x * y;
    xz += x * z;
    yy += y * y;
    yz += y * z;
    zz += z * z;
    if (x < minX) minX = x;
    else if (x > maxX) maxX = x;
    if (y < minY) minY = y;
    else if (y > maxY) maxY = y;
    if (z < minZ) minZ = z;
    else if (z > maxZ) maxZ = z;
    sumRadii += r;
    cubes += r * r * r;
    if (r > maxRadius) maxRadius = r;
  }
  const place = (out: Vec3, x: number, y: number, z: number) =>
    Vec3.set(out, origin[0] + (x0 + x) * scale, origin[1] + (y0 + y) * scale, origin[2] + (z0 + z) * scale);
  const mx = sx / n;
  const my = sy / n;
  const mz = sz / n;
  place(mean, mx, my, mz);
  place(min, minX, minY, minZ);
  place(max, maxX, maxY, maxZ);

  const s2 = scale * scale;
  const covariance = [xx - sx * mx, xy - sx * my, xz - sx * mz, yy - sy * my, yz - sy * mz, zz - sz * mz];
  for (let k = 0; k < 6; ++k) covariance[k] *= s2;
  const moments = n >= 3 ? PrincipalAxes.momentsAxesOfCovariance(mean, covariance, n) : undefined;
  const { dirA, dirB, dirC } = moments ? PrincipalAxes.calculateNormalizedAxes(moments) : NoAxes;
  const [ax, ay, az] = dirA;
  const [bx, by, bz] = dirB;
  const [ex, ey, ez] = dirC;
  let a0 = Infinity;
  let a1 = -Infinity;
  let b0 = Infinity;
  let b1 = -Infinity;
  let e0 = Infinity;
  let e1 = -Infinity;
  let reach = 0;
  for (let o = 0; o < end; o += stride) {
    const x = (data[o] - x0 - mx) * scale;
    const y = (data[o + 1] - y0 - my) * scale;
    const z = (data[o + 2] - z0 - mz) * scale;
    const a = x * ax + y * ay + z * az;
    const b = x * bx + y * by + z * bz;
    const e = x * ex + y * ey + z * ez;
    if (a < a0) a0 = a;
    if (a > a1) a1 = a;
    if (b < b0) b0 = b;
    if (b > b1) b1 = b;
    if (e < e0) e0 = e;
    if (e > e1) e1 = e;
    const d = Math.sqrt(x * x + y * y + z * z) + radii[data[o + 3] & mask];
    if (d > reach) reach = d;
  }
  const boxAxes = moments && PrincipalAxes.boxAxesOfExtents(moments, [a0, a1, b0, b1, e0, e1]);
  return { mean, min, max, radii: sumRadii, cubes, maxRadius, reach, boxAxes };
}
const NoAxes = { dirA: Vec3(), dirB: Vec3(), dirC: Vec3() };
