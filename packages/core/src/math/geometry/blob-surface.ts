/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Ludovic Autin <autin@scripps.edu>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 */

import type { RuntimeContext } from '@molstar/core/task';
import { type PositionData, type DensityData, fillGridDim } from './common.js';
import type { Boundary } from './boundary.js';
import { Box3D } from './primitives/box3d.js';
import { GridLookup3D } from './lookup3d/grid.js';
import { clusterMeans, eMeans3D, kMeans3D } from './kmeans.js';
import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { Interval } from '@molstar/core/data/int/interval';
import { bucketsByLabel } from '@molstar/core/data/util/buckets';
import { Vec3 } from '../linear-algebra/3d/vec3.js';
import { Mat4 } from '../linear-algebra/3d/mat4.js';
import { Tensor } from '../linear-algebra/tensor.js';
import { PrincipalAxes } from '../linear-algebra/matrix/principal-axes.js';
import { fasterExp, fastAcos, fastAtan2 } from '../approx.js';
import { fitSphericalHarmonics, buildRadiusLUT, sampleRadiusLUT, type RadiusLUT } from './spherical-harmonics.js';

export const DefaultBlobSurfaceProps = {
  blobSize: 30,
  method: 'grid' as 'grid' | 'clustering' | 'emeans',
  /** Lloyd iterations for `clustering`, epochs (passes over the atoms) for `emeans` */
  clusterIterations: 1,
  shape: 'ellipsoid' as 'ellipsoid' | 'sh',
  shDegree: 2,
  shRegularization: 0.05,
  resolution: 2,
  radiusOffset: 0,
  smoothness: 1.5,
};
export type BlobSurfaceProps = typeof DefaultBlobSurfaceProps;

/** `emeans`' batches an epoch (`eMeans3D`'s `batches`), the GPU's alike: see `groupAtomsByClustering` */
export const BlobEMeansBatches = 8;

export type BlobSurfaceData = { radiusFactor: number } & DensityData;

export interface EllipsoidBlob {
  kind: 'ellipsoid';
  center: Vec3;
  /** orthonormal local axis directions */
  u0: Vec3;
  u1: Vec3;
  u2: Vec3;
  /** semi-axis lengths along u0/u1/u2 (already inflated by atom radii + radiusOffset) */
  a0: number;
  a1: number;
  a2: number;
  /** representative atom id (nearest to `center`), same convention as `PositionData.id` */
  atomId: number;
}

export interface SHBlob {
  kind: 'sh';
  center: Vec3;
  /** max supported degree of the fitted real spherical-harmonics radial boundary `R(theta, phi)` */
  degree: number;
  coeffs: Float64Array;
  /** hard ceiling for `R(theta, phi)` (also used for padding): a small fixed margin over the
   * largest observed per-atom target radius, bounding any fit overshoot in unsampled directions */
  maxR: number;
  /** representative atom id (nearest to `center`), same convention as `PositionData.id` */
  atomId: number;
}

/** margin applied over the largest observed per-atom target radius when clamping/padding an SH blob's `R(theta, phi)` */
const SH_OVERSHOOT_CLAMP = 1.25;

export type Blob = EllipsoidBlob | SHBlob;

function blobMaxExtent(blob: Blob) {
  return blob.kind === 'ellipsoid' ? Math.max(blob.a0, blob.a1, blob.a2) : blob.maxR;
}

/**
 * A group of atoms belonging to one blob, given as a `[offset, offset + count)` range into
 * `array` rather than its own copy - `array` may be shared/reused across many groups (e.g. all
 * of `GridLookup3D`'s buckets live in one flat array), so building a group is a zero-copy O(1)
 * operation. Values are ordinal positions (`t`, indices into `position.indices`), same convention
 * throughout this module.
 */
interface AtomGroup {
  readonly array: ArrayLike<number>;
  readonly offset: number;
  readonly count: number;
}

/**
 * Groups atoms into a small number of spatial clusters via a uniform spatial hash grid (reusing
 * `GridLookup3D`'s existing bucket-grid construction with a fixed `blobSize` cell size, rather
 * than hand-rolling one with a `Map`): atoms are binned by cell, one group per occupied cell.
 * This is a single O(atoms) pass, no iteration. The returned groups are plain views into
 * `GridLookup3D`'s own flat `buckets.array` (no copying).
 * `GridLookup3D` also guards against pathologically large grids (tiny `blobSize` on
 * a huge structure) by capping total cell count, silently coarsening cell size if needed.
 */
function groupAtomsByGrid(position: PositionData, boundary: Boundary, blobSize: number): AtomGroup[] {
  const { offset, count, array } = GridLookup3D(position, boundary, Vec3.create(blobSize, blobSize, blobSize)).buckets;

  const groups: AtomGroup[] = new Array(offset.length);
  for (let i = 0; i < offset.length; ++i) {
    groups[i] = { array, offset: offset[i], count: count[i] };
  }
  return groups;
}

/** the atoms of each non-empty cluster, as views into one flat array */
function groupsOfAssignment(assignment: Int32Array, k: number): AtomGroup[] {
  const { array, start } = bucketsByLabel(assignment, k);
  const groups: AtomGroup[] = [];
  for (let c = 0; c < k; ++c) {
    const count = start[c + 1] - start[c];
    if (count > 0) groups.push({ array, offset: start[c], count });
  }
  return groups;
}

/**
 * Groups atoms into spatial clusters by k-means (`kMeans3D`) or e-means (`eMeans3D`), seeded from
 * `groupAtomsByGrid`'s bins (both the cluster count `k` and well-spread initial centres, for
 * free). Softens the grid method's split of atoms near a bin boundary, at the cost of
 * `iterations` passes over the atoms (Lloyd iterations for `clustering`, epochs for `emeans`).
 * The centre grid's cell is `blobSize`, about the centres' spacing. Neither reseeds nor revives an
 * emptied cluster (it keeps its centre and makes no blob), and `emeans` takes 8 batches an epoch:
 * as the GPU computes them, where a batch costs about a Lloyd pass whatever its size (an epoch of
 * 8 batches is 2-5 passes; `eMeans3D`'s 32 would be 6-24). Measured on 3j3q, 4v6x and 1m4x as
 * one grid, in mean squared distance to the centres: two epochs of 8 batches match about 8
 * Lloyd passes at `blobSize` 30 and 10 at 8, three better than 50 at 8 (32 batches: 18, 3); no
 * revival costs under 0.1% from `blobSize` 8, 0.6-1.5% at 4.
 */
async function groupAtomsByClustering(
  ctx: RuntimeContext,
  position: PositionData,
  boundary: Boundary,
  blobSize: number,
  method: 'clustering' | 'emeans',
  iterations: number,
): Promise<AtomGroup[]> {
  const initialGroups = groupAtomsByGrid(position, boundary, blobSize);
  if (initialGroups.length <= 1 || iterations < 1) return initialGroups;
  // each atom's bin: the seeds are the bins' means, and the first pass's nearest-centre search
  // starts from the atom's bin's centre
  // -1 for an atom in no bin (a non-finite coordinate): in no cluster, as in no grid group
  const initialAssignment = new Int32Array(OrderedSet.size(position.indices)).fill(-1);
  for (let c = 0; c < initialGroups.length; ++c) {
    const { array, offset, count } = initialGroups[c];
    for (let j = 0; j < count; ++j) initialAssignment[array[offset + j]] = c;
  }
  const seeds = clusterMeans(position, initialAssignment, initialGroups.length);
  const options = { cellSize: blobSize, initialAssignment };
  const { assignment, k } =
    method === 'emeans'
      ? await eMeans3D(ctx, position, seeds, {
          ...options,
          epochs: iterations,
          batches: BlobEMeansBatches,
          reviveFraction: 0,
        })
      : // no reseeding of empty clusters: as the GPU's passes compute them
        await kMeans3D(ctx, position, seeds, { ...options, iterations, reseedEmpty: false });
  return groupsOfAssignment(assignment, k);
}

/** `fitEllipsoidBlobFromGroup`'s covariance, reused across groups */
const tmpCovariance = new Float64Array(6);

/**
 * Fits a single ellipsoid blob (center + local covariance axes, inflated by the group's atom
 * radii) to one group of atoms. Groups with a single atom fall back to an isotropic sphere (no
 * covariance to fit).
 *
 * The axes are `PrincipalAxes.calculateMomentsAxes`'s, to the bit: the group's covariance is
 * accumulated while reading its atoms through `position.indices` (centred coordinates rounded to
 * float32 as that function does), then `PrincipalAxes.momentsAxesOfCovariance`; no positions
 * array is built per group.
 */
function fitEllipsoidBlobFromGroup(
  position: PositionData,
  radius: (index: number) => number,
  radiusOffset: number,
  group: AtomGroup,
): Blob {
  const { indices, x, y, z, id } = position;
  const { array, offset } = group;
  const m = group.count;
  const ia = OrderedSet.isInterval(indices) ? undefined : indices;
  const i0 = ia === undefined ? Interval.start(indices as Interval) : 0;

  let mx = 0,
    my = 0,
    mz = 0,
    avgRadius = 0;
  for (let k = 0; k < m; ++k) {
    const t = array[offset + k];
    const i = ia === undefined ? i0 + t : ia[t];
    mx += x[i];
    my += y[i];
    mz += z[i];
    avgRadius += radius(i);
  }
  mx /= m;
  my /= m;
  mz /= m;
  avgRadius = avgRadius / m + radiusOffset;
  const center = Vec3.create(mx, my, mz);

  // the covariance (unnormalised) and the representative atom, nearest to the center
  const cov = tmpCovariance;
  cov.fill(0);
  let reprT = array[offset];
  let bestDistSq = Infinity;
  for (let k = 0; k < m; ++k) {
    const t = array[offset + k];
    const i = ia === undefined ? i0 + t : ia[t];
    const dx = x[i] - mx,
      dy = y[i] - my,
      dz = z[i] - mz;
    const fx = Math.fround(dx),
      fy = Math.fround(dy),
      fz = Math.fround(dz);
    cov[0] += fx * fx;
    cov[1] += fx * fy;
    cov[2] += fx * fz;
    cov[3] += fy * fy;
    cov[4] += fy * fz;
    cov[5] += fz * fz;
    const dSq = dx * dx + dy * dy + dz * dz;
    if (dSq < bestDistSq) {
      bestDistSq = dSq;
      reprT = t;
    }
  }
  const atomId = id ? id[reprT] : reprT;

  const u0 = Vec3.create(1, 0, 0),
    u1 = Vec3.create(0, 1, 0),
    u2 = Vec3.create(0, 0, 1);
  let a0: number, a1: number, a2: number;

  if (m === 1) {
    a0 = a1 = a2 = avgRadius;
  } else {
    const axes = PrincipalAxes.momentsAxesOfCovariance(center, cov, m);
    Vec3.copy(u0, axes.dirA);
    Vec3.copy(u1, axes.dirB);
    Vec3.copy(u2, axes.dirC);

    const s0 = Vec3.magnitude(u0),
      s1 = Vec3.magnitude(u1),
      s2 = Vec3.magnitude(u2);
    // a degenerate axis (collinear or coplanar atoms; the axes come largest first) completes the frame orthonormally:
    // the degenerate axes share the mean radius, so the shape does not depend on which completion
    if (s0 > 1e-6) Vec3.scale(u0, u0, 1 / s0);
    else Vec3.set(u0, 1, 0, 0);
    if (s1 > 1e-6) Vec3.scale(u1, u1, 1 / s1);
    else Vec3.orthogonalDirection(u1, u0);
    if (s2 > 1e-6) Vec3.scale(u2, u2, 1 / s2);
    else Vec3.normalize(u2, Vec3.cross(u2, u0, u1));
    a0 = (s0 > 1e-6 ? s0 : 0) + avgRadius;
    a1 = (s1 > 1e-6 ? s1 : 0) + avgRadius;
    a2 = (s2 > 1e-6 ? s2 : 0) + avgRadius;
  }

  return { kind: 'ellipsoid', center, u0, u1, u2, a0, a1, a2, atomId };
}

/**
 * Fits a spherical-harmonics radial boundary `R(theta, phi)` (about the group's centroid) to one
 * group of atoms via `fitSphericalHarmonics` (`./spherical-harmonics`), generalizing the
 * ellipsoid's fixed quadratic boundary into an angularly-varying one that can (for `degree > 2`)
 * hug non-ellipsoidal, even mildly concave, local atom-cluster shapes. Each atom contributes one
 * sample point placed at `center + direction * targetRadius` (`targetRadius` = distance to the
 * atom + its own radius + `radiusOffset`), so the fit already sees the desired inflated boundary
 * directly as its sample radii, rather than the bare atom positions. `fitSphericalHarmonics`'s
 * Tikhonov regularization (`regularization`) keeps degenerate/sparse groups (fewer atoms than
 * SH coefficients, collinear atoms, single-atom groups, etc.) well-defined instead of
 * oscillating/overfitting.
 */
function fitSHBlobFromGroup(
  position: PositionData,
  radius: (index: number) => number,
  radiusOffset: number,
  group: AtomGroup,
  degree: number,
  regularization: number,
): Blob {
  const { indices, x, y, z, id } = position;
  const m = group.count;

  const center = Vec3();
  for (let k = 0; k < group.count; ++k) {
    const t = group.array[group.offset + k];
    const i = OrderedSet.getAt(indices, t);
    center[0] += x[i];
    center[1] += y[i];
    center[2] += z[i];
  }
  Vec3.scale(center, center, 1 / m);

  // inflated sample points `center + direction * targetRadius`, so `fitSphericalHarmonics`
  // (which samples r = |point - center|) sees the desired boundary radius directly
  const samples = new Float64Array(m * 3);
  let reprT = group.array[group.offset];
  let bestDistSq = Infinity;

  for (let k = 0; k < group.count; ++k) {
    const t = group.array[group.offset + k];
    const i = OrderedSet.getAt(indices, t);
    const dx = x[i] - center[0],
      dy = y[i] - center[1],
      dz = z[i] - center[2];
    const dSq = dx * dx + dy * dy + dz * dz;
    if (dSq < bestDistSq) {
      bestDistSq = dSq;
      reprT = t;
    }

    const dist = Math.sqrt(dSq);
    const targetR = dist + radius(i) + radiusOffset;
    const ux = dist > 1e-8 ? dx / dist : 1,
      uy = dist > 1e-8 ? dy / dist : 0,
      uz = dist > 1e-8 ? dz / dist : 0;
    samples[k * 3] = center[0] + ux * targetR;
    samples[k * 3 + 1] = center[1] + uy * targetR;
    samples[k * 3 + 2] = center[2] + uz * targetR;
  }

  const fit = fitSphericalHarmonics(samples, center, degree, undefined, regularization);
  const atomId = id ? id[reprT] : reprT;

  // hard ceiling (used both for grid padding and, in computeBlobSurface, to clamp R(theta, phi)
  // itself) over the max observed target radius - bounds any residual fit overshoot in
  // unsampled directions to a small, fixed margin regardless of degree/sample distribution
  return { kind: 'sh', center, degree, coeffs: fit.coeffs, maxR: fit.rMax * SH_OVERSHOOT_CLAMP, atomId };
}

/**
 * Coarsens atoms into a small number of "blobs": atoms are first grouped either by a uniform
 * spatial hash grid (`method: 'grid'`, single O(atoms) pass) or refined further via k-means or
 * e-means seeded from that same grid (`method: 'clustering'` or `'emeans'`, softens the grid's
 * atoms-near-a-bin-boundary-split artifact at the cost of `clusterIterations` extra passes), then
 * each group's atoms are fit to either an ellipsoid (`shape: 'ellipsoid'`) or a
 * spherical-harmonics radial boundary (`shape: 'sh'`).
 */
export async function fitBlobs(
  ctx: RuntimeContext,
  position: PositionData,
  boundary: Boundary,
  radius: (index: number) => number,
  props: BlobSurfaceProps,
): Promise<{ blobs: Blob[]; maxSemiAxis: number }> {
  const { blobSize, radiusOffset, method, clusterIterations, shape, shDegree, shRegularization } = props;

  const groups =
    method === 'grid'
      ? groupAtomsByGrid(position, boundary, blobSize)
      : await groupAtomsByClustering(ctx, position, boundary, blobSize, method, clusterIterations);

  const blobs: Blob[] = [];
  for (let i = 0, il = groups.length; i < il; ++i) {
    blobs.push(
      shape === 'sh'
        ? fitSHBlobFromGroup(position, radius, radiusOffset, groups[i], shDegree, shRegularization)
        : fitEllipsoidBlobFromGroup(position, radius, radiusOffset, groups[i]),
    );
    if (ctx.shouldUpdate) await ctx.update({ message: 'fitting blobs', current: i, max: il });
  }

  let maxSemiAxis = 0;
  for (const b of blobs) {
    const maxA = blobMaxExtent(b);
    if (maxA > maxSemiAxis) maxSemiAxis = maxA;
  }

  return { blobs, maxSemiAxis };
}

/** half-widths, along world x/y/z, of the axis-aligned bounding box of an ellipsoid scaled by `cutoff` */
function ellipsoidWorldPad(
  out: Vec3,
  u0: Vec3,
  u1: Vec3,
  u2: Vec3,
  a0: number,
  a1: number,
  a2: number,
  cutoff: number,
) {
  for (let axis = 0; axis < 3; ++axis) {
    const e0 = a0 * u0[axis],
      e1 = a1 * u1[axis],
      e2 = a2 * u2[axis];
    out[axis] = cutoff * Math.sqrt(e0 * e0 + e1 * e1 + e2 * e2);
  }
  return out;
}

/**
 * The grid of a blob field holding `box` (the blobs' padded boxes) and a cell beyond: its points on the world lattice
 * of `resolution` (`min` a multiple of it), so that any grid holding the blobs samples the same points (a GPU's laid
 * out before its blobs are known; a box that moves samples the same lattice, no jitter between frames)
 */
export function getBlobGridLayout(box: Box3D, resolution: number) {
  const min = Vec3();
  const dim = Vec3();
  for (let d = 0; d < 3; ++d) {
    const first = Math.floor(box.min[d] / resolution) - 1;
    min[d] = first * resolution;
    dim[d] = Math.ceil(box.max[d] / resolution) + 1 - first + 1;
  }
  return { min, dim };
}

/**
 * Estimates the density of the atom point cloud with a small number of ellipsoid "blobs"
 * (`fitBlobs`), then accumulates their union directly into a dense grid. The grid box is the
 * TIGHT union of each individual blob's own padded extent (`center ± pad`, not the atoms'
 * bounding box expanded uniformly by the single largest blob) - this avoids one big/outlier blob
 * forcing wasted padding across the entire box, which matters most for sparse/spread-out
 * structures (elongated chains, multi-domain assemblies) where most of the atoms' own bounding
 * box is otherwise empty space between blobs. `resolution` (grid cell size) is left entirely to
 * the caller - unlike `blobSize`, it's not auto-derived here, so callers that want a smooth
 * high-resolution mesh over big blobs can still ask for one; keeping the box tight is what keeps
 * that affordable instead of also depending on a coarse resolution to avoid blowing up cell count.
 */
export async function computeBlobSurface(
  ctx: RuntimeContext,
  position: PositionData,
  boundary: Boundary,
  radius: (index: number) => number,
  props: BlobSurfaceProps,
): Promise<BlobSurfaceData> {
  const { resolution, smoothness, shDegree } = props;
  const alpha = smoothness;
  const scaleFactor = 1 / resolution;

  const { blobs } = await fitBlobs(ctx, position, boundary, radius, props);

  const cutoff = 2; // matches the existing "2x radius" density cutoff convention
  const cutoffSq = cutoff * cutoff;

  // per-blob world-space padding, computed once and reused both for the tight box union below
  // and for the splat loop's local cell range (avoids recomputing it twice per blob)
  const blobPads: Vec3[] = [];
  let maxSemiAxis = 0;
  const boxMin = Vec3.create(Infinity, Infinity, Infinity);
  const boxMax = Vec3.create(-Infinity, -Infinity, -Infinity);

  for (const blob of blobs) {
    const maxExtent = blobMaxExtent(blob);
    if (maxExtent > maxSemiAxis) maxSemiAxis = maxExtent;

    const padVec = Vec3();
    if (blob.kind === 'ellipsoid') {
      ellipsoidWorldPad(padVec, blob.u0, blob.u1, blob.u2, blob.a0, blob.a1, blob.a2, cutoff);
    } else {
      Vec3.set(padVec, maxExtent * cutoff, maxExtent * cutoff, maxExtent * cutoff);
    }
    blobPads.push(padVec);

    for (let axis = 0; axis < 3; ++axis) {
      const lo = blob.center[axis] - padVec[axis];
      const hi = blob.center[axis] + padVec[axis];
      if (lo < boxMin[axis]) boxMin[axis] = lo;
      if (hi > boxMax[axis]) boxMax[axis] = hi;
    }
  }

  const { min, dim } =
    blobs.length > 0
      ? getBlobGridLayout(Box3D.create(boxMin, boxMax), resolution)
      : getBlobGridLayout(boundary.box, resolution);
  // console.log(`computeBlobSurface: ${blobs.length} blobs, grid dim = ${dim[0]} x ${dim[1]} x ${dim[2]}`);

  const space = Tensor.Space(dim, [0, 1, 2], Float32Array);
  const data = space.create();
  const field = Tensor.create(space, data);

  const idData = space.create();
  idData.fill(-1);
  const idField = Tensor.create(space, idData);

  const [dimX, dimY, dimZ] = dim;
  const iu = dimZ,
    iv = dimY,
    iuv = iu * iv;

  const gridx = fillGridDim(dim[0], min[0], resolution);
  const gridy = fillGridDim(dim[1], min[1], resolution);
  const gridz = fillGridDim(dim[2], min[2], resolution);

  const densData = space.create();
  // The SH radius lookup tables (see `buildRadiusLUT`'s docstring for why they exist), a blob's rows by its reach in
  // cells: a row a cell along its widest arc (`pi` times the reach), its columns twice its rows, as the cells it can
  // tell apart; at least `2 shDegree + 1` rows (degree-`shDegree` detail without aliasing), at most
  // `6 (shDegree + 1)` (oversampled for a smooth bilinear blend), a small blob's table no larger than its cells.
  // One table kept per size, reused across the blobs.
  const shLUTMinTheta = 2 * shDegree + 1;
  const shLUTMaxTheta = 6 * (shDegree + 1);
  const shLUTs = new Map<number, RadiusLUT>();

  for (let bi = 0; bi < blobs.length; ++bi) {
    if (ctx.shouldUpdate) await ctx.update({ message: 'filling density grid', current: bi, max: blobs.length });

    const blob = blobs[bi];
    const { center, atomId } = blob;
    const maxExtent = blobMaxExtent(blob);
    const padVec = blobPads[bi];

    const iax = Math.floor(scaleFactor * (center[0] - min[0]));
    const iay = Math.floor(scaleFactor * (center[1] - min[1]));
    const iaz = Math.floor(scaleFactor * (center[2] - min[2]));

    const ngx = Math.ceil(padVec[0] * scaleFactor);
    const ngy = Math.ceil(padVec[1] * scaleFactor);
    const ngz = Math.ceil(padVec[2] * scaleFactor);

    const begX = Math.max(0, iax - ngx);
    const begY = Math.max(0, iay - ngy);
    const begZ = Math.max(0, iaz - ngz);
    const endX = Math.min(dimX, iax + ngx + 2);
    const endY = Math.min(dimY, iay + ngy + 2);
    const endZ = Math.min(dimZ, iaz + ngz + 2);

    if (blob.kind === 'ellipsoid') {
      const { u0, u1, u2, a0, a1, a2 } = blob;
      const a0Sq = a0 * a0,
        a1Sq = a1 * a1,
        a2Sq = a2 * a2;
      // Along a row (`dx`, `dy` fixed) `q` is a quadratic in `dz`, `qa dz^2 + qb dz + qc`: only the
      // row's cells within its roots can be inside, so the row is scanned there (one cell of margin
      // each side, and the cutoff's, for the rounding of the grid coordinates), the voxel test kept.
      // The padded box is the ellipsoid's bounding box, which it fills at most half of.
      const w0 = u0[2] / a0Sq,
        w1 = u1[2] / a1Sq,
        w2 = u2[2] / a2Sq;
      const qa = u0[2] * w0 + u1[2] * w1 + u2[2] * w2;
      const qLimit = cutoffSq * (1 + 1e-6);

      for (let xi = begX; xi < endX; ++xi) {
        const dx = gridx[xi] - center[0];
        const xIdx = xi * iuv;
        for (let yi = begY; yi < endY; ++yi) {
          const dy = gridy[yi] - center[1];
          const m0 = dx * u0[0] + dy * u0[1],
            m1 = dx * u1[0] + dy * u1[1],
            m2 = dx * u2[0] + dy * u2[1];
          const qb = 2 * (m0 * w0 + m1 * w1 + m2 * w2);
          const qc = (m0 * m0) / a0Sq + (m1 * m1) / a1Sq + (m2 * m2) / a2Sq - qLimit;
          const disc = qb * qb - 4 * qa * qc;
          if (disc < 0) continue;
          const sq = Math.sqrt(disc);
          const zLo = center[2] + (-qb - sq) / (2 * qa),
            zHi = center[2] + (-qb + sq) / (2 * qa);
          const rowBegZ = Math.max(begZ, Math.floor((zLo - min[2]) * scaleFactor) - 1);
          const rowEndZ = Math.min(endZ, Math.ceil((zHi - min[2]) * scaleFactor) + 2);
          const xyIdx = yi * iu + xIdx;
          for (let zi = rowBegZ; zi < rowEndZ; ++zi) {
            const dz = gridz[zi] - center[2];

            const l0 = dx * u0[0] + dy * u0[1] + dz * u0[2];
            const l1 = dx * u1[0] + dy * u1[1] + dz * u1[2];
            const l2 = dx * u2[0] + dy * u2[1] + dz * u2[2];
            const q = (l0 * l0) / a0Sq + (l1 * l1) / a1Sq + (l2 * l2) / a2Sq;

            if (q <= cutoffSq) {
              const dens = fasterExp(-alpha * q);
              const idx = zi + xyIdx;
              data[idx] += dens;
              if (dens > densData[idx]) {
                densData[idx] = dens;
                idData[idx] = atomId;
              }
            }
          }
        }
      }
    } else {
      const { degree, coeffs } = blob;
      const minR = 1e-3;
      // one O(nTheta * degree^2 + tableSize * degree) build per blob instead of an O(degree^2) reconstruction
      // per voxel - see `buildRadiusLUT`'s docstring; the table of its size reused/overwritten in place
      const nTheta = Math.min(
        shLUTMaxTheta,
        Math.max(shLUTMinTheta, Math.ceil(Math.PI * maxExtent * cutoff * scaleFactor)),
      );
      const shLUT = buildRadiusLUT(coeffs, degree, nTheta, 2 * nTheta, minR, maxExtent, shLUTs.get(nTheta));
      shLUTs.set(nTheta, shLUT);

      // A voxel is inside only within `cutoff` times the radius in its direction, and no sampled
      // radius exceeds the table's largest (a bilinear blend of its entries; the margin covers
      // rounding), so voxels beyond `reach` are skipped without changing the field. The table's
      // largest is about half of `maxExtent` (the clamp, which keeps headroom over the fit), so
      // the scan visits about a sixth of the padded box; of that box only ~3% of voxels were in.
      let lutMax = minR;
      for (const v of shLUT.values) if (v > lutMax) lutMax = v;
      const reach = Math.min(maxExtent, lutMax * (1 + 1e-6)) * cutoff;
      const reachSq = reach * reach;
      const ng = Math.ceil(reach * scaleFactor);
      const shBegX = Math.max(begX, iax - ng),
        shBegY = Math.max(begY, iay - ng),
        shBegZ = Math.max(begZ, iaz - ng);
      const shEndX = Math.min(endX, iax + ng + 2),
        shEndY = Math.min(endY, iay + ng + 2),
        shEndZ = Math.min(endZ, iaz + ng + 2);

      for (let xi = shBegX; xi < shEndX; ++xi) {
        const dx = gridx[xi] - center[0];
        const xIdx = xi * iuv;
        for (let yi = shBegY; yi < shEndY; ++yi) {
          const dy = gridy[yi] - center[1];
          const dxySq = dx * dx + dy * dy;
          if (dxySq > reachSq) continue;
          const xyIdx = yi * iu + xIdx;
          for (let zi = shBegZ; zi < shEndZ; ++zi) {
            const dz = gridz[zi] - center[2];

            const dist = Math.sqrt(dxySq + dz * dz);
            if (dist > reach) continue;

            // `dist` is already the radius `toSpherical` would recompute internally,
            // so the direction is derived from it directly rather than re-deriving it
            const cosTheta = dist > 1e-12 ? dz / dist : 1;
            const r = sampleRadiusLUT(shLUT, fastAcos(cosTheta), fastAtan2(dy, dx));
            // r is already clamped to [minR, maxExtent] - baked into the LUT at build time

            const q = (dist * dist) / (r * r);
            if (q <= cutoffSq) {
              const dens = fasterExp(-alpha * q);
              const idx = zi + xyIdx;
              data[idx] += dens;
              if (dens > densData[idx]) {
                densData[idx] = dens;
                idData[idx] = atomId;
              }
            }
          }
        }
      }
    }
  }

  const transform = Mat4.identity();
  Mat4.fromScaling(transform, Vec3.create(resolution, resolution, resolution));
  Mat4.setTranslation(transform, min);

  return { field, idField, transform, radiusFactor: 1, resolution, maxRadius: maxSemiAxis };
}
