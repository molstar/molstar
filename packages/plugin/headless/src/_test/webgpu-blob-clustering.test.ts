/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Interval } from '@molstar/core/data/int/interval';
import {
  BlobEMeansBatches,
  computeBlobSurface,
  DefaultBlobSurfaceProps,
  fitBlobs,
  getBlobGridLayout,
} from '@molstar/core/math/geometry/blob-surface';
import { Box3D } from '@molstar/core/math/geometry/primitives/box3d';
import { getBoundary } from '@molstar/core/math/geometry/boundary';
import type { PositionData } from '@molstar/core/math/geometry/common';
import { clusterMeans, eMeans3D, kMeans3DSync } from '@molstar/core/math/geometry/kmeans';
import { getNormFactors, reconstructRadius, shTermCount } from '@molstar/core/math/geometry/spherical-harmonics';
import { GridLookup3D } from '@molstar/core/math/geometry/lookup3d/grid';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import type { StorageBuffer } from '@molstar/graphics/gl/compute';
import {
  BlobClusteringKernels,
  BlobFieldRecordWords,
  type BlobGridSegment,
  BlobVec4s,
  createBlobClustering,
  getBlobVec4s,
  readBlobFieldRecord,
} from '@molstar/graphics/gl/compute/blob-surface';
import { DefaultPluginSpec } from '@molstar/plugin/default-spec';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

/** `count` positions of a fixed sequence (a linear congruential generator) in a cube of `extent` at `origin` */
function unit(count: number, extent: number, origin: number, seed: number): PositionData {
  const x = new Float32Array(count),
    y = new Float32Array(count),
    z = new Float32Array(count);
  let s = seed;
  const next = () => {
    s = (Math.imul(s, 1103515245) + 12345) >>> 0;
    return (s / 2 ** 32) * extent + origin;
  };
  for (let i = 0; i < count; ++i) {
    x[i] = next();
    y[i] = next();
    z[i] = next();
  }
  return { x, y, z, indices: Interval.ofLength(count) };
}

const BlobSize = 12;
const RadiusOffset = 0.5;

/** an atom's radius, by its index in its unit */
const radius = (i: number) => 1 + (i % 3) * 0.25;
const Iterations = 3;

/**
 * A batch of units: a few atoms a bin, a sparse one (clusters that empty in Lloyd's passes), a single atom, and bins
 * of more than a thousand atoms (the sort's blocks past a workgroup)
 */
function batch() {
  const units = [unit(5000, 60, -30, 1), unit(3000, 200, 10, 2), unit(1, 1, 5, 3), unit(3000, 10, 40, 4)];
  const atomCount = units.reduce((n, u) => n + u.x.length, 0);
  const data = new Float32Array(atomCount * 4);
  const segments: BlobGridSegment[] = [];
  let atomStart = 0;
  for (const u of units) {
    const n = u.x.length;
    for (let i = 0; i < n; ++i) data.set([u.x[i], u.y[i], u.z[i], radius(i)], (atomStart + i) * 4);
    segments.push({ atomStart, atomCount: n, box: getBoundary(u).box });
    atomStart += n;
  }
  return { units, atomCount, data, segments };
}

/** each bin of `GridLookup3D` (the CPU's grid grouping) as a cluster: the atoms' clusters, the bins' atoms and means */
function gridBins(u: PositionData) {
  const n = u.x.length;
  const { offset, count, array } = GridLookup3D(u, getBoundary(u), Vec3.create(BlobSize, BlobSize, BlobSize)).buckets;
  const assignment = new Int32Array(n);
  for (let b = 0; b < offset.length; ++b) {
    for (let j = 0; j < count[b]; ++j) assignment[array[offset[b] + j]] = b;
  }
  const atoms = Array.from(offset, (o, b) => Array.from(array.subarray(o, o + count[b])));
  return { k: offset.length, assignment, atoms, means: clusterMeans(u, assignment, offset.length) };
}

async function readResult(
  atomCount: number,
  result: NonNullable<ReturnType<ReturnType<typeof createBlobClustering>['run']>>,
) {
  const read = (b: StorageBuffer, bytes: number) => b.readAsync(0, bytes);
  const groupCount = new Uint32Array(await result.groupCount.readAsync())[0];
  return {
    groupCount,
    sorted: new Uint32Array(await read(result.sorted, atomCount * 4)),
    groups: new Uint32Array(await read(result.groups, groupCount * 8)),
    means: new Float32Array(await read(result.means, groupCount * 16)),
    assignment: new Uint32Array(await read(result.assignment, atomCount * 4)),
  };
}

describe.skipIf(!WebGPU.module)('blob surface clustering on WebGPU', () => {
  it("bins each unit's atoms as the CPU's grid and takes their means, the same at every run", async () => {
    const { units, atomCount, data, segments } = batch();
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 });
    try {
      await plugin.init();
      const compute = plugin.canvas3d!.graphics.compute!;
      await compute.prepareKernels(BlobClusteringKernels);
      // the CPU's bins: each bucket's atoms (by index in the batch) and the mean
      const expected: { atoms: number[]; mean: Vec3 }[] = [];
      units.forEach((u, k) => {
        const { atoms, means } = gridBins(u);
        atoms.forEach((a, b) => {
          const mean = Vec3.create(means.x[b], means.y[b], means.z[b]);
          expected.push({ atoms: a.map((t) => segments[k].atomStart + t), mean });
        });
      });
      expect(expected.some((e) => e.atoms.length > 1000)).toBe(true);

      const atoms = compute.createBuffer(data.byteLength, 'atoms');
      atoms.write(data);
      const clustering = createBlobClustering(compute);
      const first = await readResult(atomCount, clustering.run(atoms, segments, BlobSize)!);
      expect(first.groupCount).toBe(expected.length);
      let meanError = 0;
      expected.forEach((e, b) => {
        const start = first.groups[b * 2];
        const count = first.groups[b * 2 + 1];
        expect(Array.from(first.sorted.subarray(start, start + count))).toEqual(e.atoms);
        for (const i of e.atoms) expect(first.assignment[i]).toBe(b);
        expect(first.means[b * 4 + 3]).toBe(count);
        for (let d = 0; d < 3; ++d) meanError = Math.max(meanError, Math.abs(first.means[b * 4 + d] - e.mean[d]));
      });
      // f32 against the CPU's f64
      expect(meanError).toBeLessThan(1e-3);

      const second = await readResult(atomCount, clustering.run(atoms, segments, BlobSize)!);
      expect(second).toEqual(first);

      clustering.destroy();
      atoms.destroy();
    } finally {
      plugin.dispose();
    }
  }, 60_000);

  // `kMeans3DSync` from the bins' means, without reseeding: the atoms' clusters equal but within 1e-4 Å of a tie
  // (the GPU's distances in f32), an emptied cluster keeping its centre
  it("clusters each unit's atoms as the CPU's Lloyd passes, the same at every run", async () => {
    const { units, atomCount, data, segments } = batch();
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 });
    try {
      await plugin.init();
      const compute = plugin.canvas3d!.graphics.compute!;
      await compute.prepareKernels(BlobClusteringKernels);
      const atoms = compute.createBuffer(data.byteLength, 'atoms');
      atoms.write(data);
      const clustering = createBlobClustering(compute);
      const gpu = await readResult(atomCount, clustering.run(atoms, segments, BlobSize, Iterations)!);

      let groupOffset = 0;
      let empty = 0;
      let mismatches = 0;
      let meanError = 0;
      units.forEach((u, k) => {
        const bins = gridBins(u);
        const cpu = kMeans3DSync(u, bins.means, {
          iterations: Iterations,
          initialAssignment: bins.assignment,
          cellSize: BlobSize,
          reseedEmpty: false,
        });
        const { atomStart } = segments[k];
        const counts = new Int32Array(bins.k);
        for (let t = 0; t < u.x.length; ++t) {
          const a = cpu.assignment[t];
          counts[a]++;
          const g = gpu.assignment[atomStart + t] - groupOffset;
          if (g === a) continue;
          mismatches++;
          // a tie: the GPU's cluster as near as the CPU's, by the CPU's centres
          const d = (c: number) =>
            Math.hypot(u.x[t] - cpu.centroids.x[c], u.y[t] - cpu.centroids.y[c], u.z[t] - cpu.centroids.z[c]);
          expect(d(g) - d(a)).toBeLessThan(1e-4);
        }
        for (let c = 0; c < bins.k; ++c) {
          const b = groupOffset + c;
          const start = gpu.groups[b * 2];
          const count = gpu.groups[b * 2 + 1];
          if (counts[c] === 0) empty++;
          // a group's atoms: those of its cluster, in order
          const members = Array.from(gpu.sorted.subarray(start, start + count));
          for (let j = 0; j < count; ++j) {
            expect(gpu.assignment[members[j]]).toBe(b);
            if (j > 0) expect(members[j]).toBeGreaterThan(members[j - 1]);
          }
          const m = [cpu.centroids.x[c], cpu.centroids.y[c], cpu.centroids.z[c]];
          for (let d = 0; d < 3; ++d) meanError = Math.max(meanError, Math.abs(gpu.means[b * 4 + d] - m[d]));
        }
        groupOffset += bins.k;
      });
      expect(gpu.groupCount).toBe(groupOffset);
      expect(empty).toBeGreaterThan(0);
      expect(mismatches).toBeLessThan(atomCount * 1e-3);
      expect(meanError).toBeLessThan(1e-3);

      const again = await readResult(atomCount, clustering.run(atoms, segments, BlobSize, Iterations)!);
      expect(again).toEqual(gpu);

      clustering.destroy();
      atoms.destroy();
    } finally {
      plugin.dispose();
    }
  }, 60_000);

  // `eMeans3D` as the blob grouping runs it (8 batches an epoch, no revival) from the bins' means: the same batches
  // (a hash of the atom's place and the epoch), so the atoms' clusters equal the CPU's but for a few near a tie (the
  // GPU's centres in f32: a flipped tie moves its two centres, which can flip a few more later)
  for (const epochs of [1, 2]) {
    it(`clusters each unit's atoms as the CPU's e-means (${epochs} epochs), the same at every run`, async () => {
      const { units, atomCount, data, segments } = batch();
      const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 });
      try {
        await plugin.init();
        const compute = plugin.canvas3d!.graphics.compute!;
        await compute.prepareKernels(BlobClusteringKernels);
        const atoms = compute.createBuffer(data.byteLength, 'atoms');
        atoms.write(data);
        const clustering = createBlobClustering(compute);
        const gpu = await readResult(atomCount, clustering.run(atoms, segments, BlobSize, epochs, 'emeans')!);

        let groupOffset = 0;
        let mismatches = 0;
        let compared = 0;
        let meanError = 0;
        for (let k = 0; k < units.length; ++k) {
          const u = units[k];
          const bins = gridBins(u);
          const cpu = await eMeans3D(SyncRuntimeContext, u, bins.means, {
            epochs,
            initialAssignment: bins.assignment,
            cellSize: BlobSize,
            batches: BlobEMeansBatches,
            reviveFraction: 0,
          });
          const { atomStart } = segments[k];
          const same = new Uint8Array(bins.k).fill(1);
          for (let t = 0; t < u.x.length; ++t) {
            const a = cpu.assignment[t];
            const g = gpu.assignment[atomStart + t] - groupOffset;
            if (g === a) continue;
            mismatches++;
            same[a] = 0;
            if (g >= 0 && g < bins.k) same[g] = 0;
          }
          const cpuMeans = clusterMeans(u, cpu.assignment, bins.k);
          for (let c = 0; c < bins.k; ++c) {
            const b = groupOffset + c;
            const start = gpu.groups[b * 2];
            const count = gpu.groups[b * 2 + 1];
            // a group's atoms: those of its cluster, in order
            const members = Array.from(gpu.sorted.subarray(start, start + count));
            for (let j = 0; j < count; ++j) {
              expect(gpu.assignment[members[j]]).toBe(b);
              if (j > 0) expect(members[j]).toBeGreaterThan(members[j - 1]);
            }
            if (!same[c] || count === 0) continue;
            compared++;
            const m = [cpuMeans.x[c], cpuMeans.y[c], cpuMeans.z[c]];
            for (let d = 0; d < 3; ++d) meanError = Math.max(meanError, Math.abs(gpu.means[b * 4 + d] - m[d]));
          }
          groupOffset += bins.k;
        }
        expect(gpu.groupCount).toBe(groupOffset);
        expect(mismatches).toBeLessThan(atomCount * 1e-3);
        expect(compared).toBeGreaterThan(groupOffset * 0.9);
        expect(meanError).toBeLessThan(1e-3);

        const again = await readResult(atomCount, clustering.run(atoms, segments, BlobSize, epochs, 'emeans')!);
        expect(again).toEqual(gpu);

        clustering.destroy();
        atoms.destroy();
      } finally {
        plugin.dispose();
      }
    }, 60_000);
  }

  // the field of the blobs in bricks, each unit's grid its atoms' box padded on the world lattice: per cell the sum of
  // the GPU's blobs' `exp(-α q)` within the CPU's cell ranges (in f64 from their f32 parameters) and the group of the
  // largest, every marked brick kept and the blobs' cells within each grid; `computeBlobSurface` on the same lattice,
  // its cells in kept bricks. Spherical-harmonics blobs alike, `q` by the radius from their coefficients (the CPU's a
  // table of them). Quick: the grid's ellipsoids and spherical harmonics of degree 6, the single atom's and the dense
  // unit's checked; medium: the clustering's, every unit
  for (const [iterations, checked, minCells, options, sh] of [
    [0, [2, 3], 500, {}, undefined],
    [0, [2, 3], 500, {}, { degree: 6, regularization: 0.05 }],
    [2, [0, 1, 2, 3], 100_000, { tags: ['medium'] }, undefined],
    [2, [0, 1, 2, 3], 100_000, { tags: ['medium'] }, { degree: 4, regularization: 0.05 }],
  ] as const) {
    it(
      `fills the field of each unit's blobs (${iterations ? 'clustering' : 'grid'}${sh ? `, spherical harmonics of degree ${sh.degree}` : ''})`,
      options,
      async () => {
        const { units, data, segments } = batch();
        const resolution = 2;
        const smoothness = DefaultBlobSurfaceProps.smoothness;
        const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 });
        try {
          await plugin.init();
          const compute = plugin.canvas3d!.graphics.compute!;
          await compute.prepareKernels(BlobClusteringKernels);
          const atoms = compute.createBuffer(data.byteLength, 'atoms');
          atoms.write(data);
          const B = 8;
          // the units' grids stacked along z, a slab of bricks each with a cell beyond
          const layoutOf = (grids: { min: Vec3; dim: Vec3 }[]) => {
            const bx = Math.max(...grids.map((g) => Math.ceil(g.dim[0] / B)));
            const by = Math.max(...grids.map((g) => Math.ceil(g.dim[1] / B)));
            let bz = 0;
            const fieldSegments = grids.map((g) => {
              const originZ = bz;
              bz += Math.ceil((g.dim[2] + 1) / B);
              return { min: g.min, dim: g.dim, originZ, capacity: bx * by * (bz - originZ) };
            });
            const capacity = fieldSegments.reduce((n, f) => n + f.capacity, 0);
            return { brickDim: Vec3.create(bx, by, bz), segments: fieldSegments, capacity };
          };
          // first each unit's atoms' box padded by a bound of a blob's pad, then the blobs' cell ranges of its record
          // and the marks' two cells around (a unit's first brick layer marked)
          const reach = 2 * (2 * BlobSize + 1.5 + RadiusOffset) * (sh ? 1.25 : 1);
          const padded = layoutOf(
            units.map((u) =>
              getBlobGridLayout(
                Box3D.expand(Box3D(), getBoundary(u).box, Vec3.create(reach, reach, reach)),
                resolution,
              ),
            ),
          );

          // within WebGPU's default storage binding (128 MiB, a software Vulkan's), not only this device's
          expect(padded.capacity * 8 ** 3 * 8).toBeLessThanOrEqual(128 * 2 ** 20);

          const clustering = createBlobClustering(compute);
          const run = clustering.run(atoms, segments, BlobSize, iterations)!;
          const fit = clustering.fit(RadiusOffset, sh);
          const vec4s = getBlobVec4s(sh?.degree);
          const first = clustering.field(padded, resolution, smoothness)!;
          const recordBytes = units.length * BlobFieldRecordWords * 4;
          const firstRecords = new Uint32Array(await first.records.readAsync(0, recordBytes));
          const layout = layoutOf(
            padded.segments.map((f, k) => {
              const { beg, end } = readBlobFieldRecord(firstRecords, k * BlobFieldRecordWords);
              const min = Vec3.create(0, 0, 0);
              const dim = Vec3.create(0, 0, 0);
              for (let d = 0; d < 3; ++d) {
                min[d] = (Math.round(f.min[d] / resolution) + beg[d] - 2) * resolution;
                dim[d] = end[d] - beg[d] + 4;
              }
              return { min, dim };
            }),
          );
          const bricks = clustering.field(layout, resolution, smoothness)!;
          const fieldSegments = layout.segments;
          const [bx, by, bz] = layout.brickDim;
          const capacity = layout.capacity;
          const groupCount = new Uint32Array(await run.groupCount.readAsync())[0];
          const blobs = new Float32Array(await fit.blobs.readAsync(0, groupCount * vec4s * 16));
          const blobAtoms = new Uint32Array(await fit.blobAtoms.readAsync(0, groupCount * 4));
          const degree = sh?.degree ?? 0;
          const terms = new Float64Array(shTermCount(degree));
          const legendre = new Float64Array(((degree + 1) * (degree + 2)) / 2);
          const norm = getNormFactors(degree);
          const brickCount = bx * by * bz;
          const meta = new Uint32Array(await bricks.meta.readAsync(0, (2 + brickCount) * 4));
          const cells = capacity * B ** 3;
          const values = new Float32Array(await bricks.data.readAsync(0, cells * 8));
          const groups = new Uint32Array(values.buffer, cells * 4);
          const records = new Uint32Array(await bricks.records.readAsync(0, recordBytes));
          expect(meta[0]).toBe(meta[1]);

          let compared = 0;
          let valueError = 0;
          let cutoffFlips = 0;
          let groupMismatches = 0;
          let cpuCells = 0;
          let unkeptNeighbours = 0;
          // cells of the reference not kept: only of a blob within f32's rounding of the cutoff (another device's)
          let missedMax = 0;
          for (const k of checked) {
            const f = fieldSegments[k];
            const { atomStart, atomCount } = segments[k];
            const record = readBlobFieldRecord(records, k * BlobFieldRecordWords);
            expect(record.kept).toBe(record.marked);
            for (let d = 0; d < 3; ++d) {
              expect(record.beg[d]).toBeGreaterThanOrEqual(0);
              expect(record.end[d]).toBeLessThanOrEqual(f.dim[d]);
            }
            // a cell of the unit's grid in the bricks: its brick's slot, -1 not kept
            const gpuCell = (x: number, y: number, z: number) => {
              const s = [x, y, z + f.originZ * B];
              const brick = Math.floor(s[0] / B) + Math.floor(s[1] / B) * bx + Math.floor(s[2] / B) * bx * by;
              const slot = meta[2 + brick];
              return slot === 0 ? -1 : (slot - 1) * 512 + (s[0] % B) + (s[1] % B) * 8 + (s[2] % B) * 64;
            };

            // the reference over the blobs' cell range
            const [x0, y0, z0] = record.beg;
            const [nx, ny, nz] = [0, 1, 2].map((d) => record.end[d] - record.beg[d]);
            const sum = new Float64Array(nx * ny * nz);
            const best = new Float64Array(nx * ny * nz);
            const bestAtom = new Int32Array(nx * ny * nz).fill(-1);
            for (let g = 0; g < groupCount; ++g) {
              const atom = blobAtoms[g];
              if (atom < atomStart || atom >= atomStart + atomCount) continue;
              const o = g * vec4s * 4;
              const coeffs = sh ? blobs.subarray(o + 20, o + 20 + shTermCount(sh.degree)) : undefined;
              const beg: number[] = [];
              const end: number[] = [];
              for (let d = 0; d < 3; ++d) {
                const ia = Math.floor((blobs[o + d] - f.min[d]) / resolution);
                const ng = Math.ceil(blobs[o + 16 + d] / resolution);
                beg.push(ia - ng);
                end.push(ia + ng + 2);
              }
              for (let x = beg[0]; x < end[0]; ++x) {
                for (let y = beg[1]; y < end[1]; ++y) {
                  for (let z = beg[2]; z < end[2]; ++z) {
                    const p = [f.min[0] + x * resolution, f.min[1] + y * resolution, f.min[2] + z * resolution];
                    let q = 0;
                    if (coeffs) {
                      const [dx, dy, dz] = [0, 1, 2].map((d) => p[d] - blobs[o + d]);
                      const dist = Math.hypot(dx, dy, dz);
                      const cosTheta = dist > 1e-12 ? dz / dist : 1;
                      const r = reconstructRadius(coeffs, degree, cosTheta, Math.atan2(dy, dx), terms, legendre, norm);
                      q = (dist * dist) / Math.min(Math.max(r, 1e-3), blobs[o + 3]) ** 2;
                    } else {
                      for (let j = 1; j <= 3; ++j) {
                        let l = 0;
                        for (let d = 0; d < 3; ++d) l += (p[d] - blobs[o + d]) * blobs[o + 4 * j + d];
                        q += l * l;
                      }
                    }
                    if (q > 4) continue;
                    const i = ((x - x0) * ny + y - y0) * nz + z - z0;
                    const e = Math.exp(-smoothness * q);
                    sum[i] += e;
                    if (e > best[i]) {
                      best[i] = e;
                      bestAtom[i] = atom - atomStart;
                    }
                  }
                }
              }
            }
            const flip = Math.exp(-4 * smoothness);
            for (let x = 0; x < nx; ++x) {
              for (let y = 0; y < ny; ++y) {
                for (let z = 0; z < nz; ++z) {
                  const i = (x * ny + y) * nz + z;
                  const c = gpuCell(x + x0, y + y0, z + z0);
                  if (sum[i] > 0 && c < 0) missedMax = Math.max(missedMax, sum[i]);
                  else if (sum[i] > 0) {
                    // the cells two away (an edge's points and their normals' differences) kept
                    for (let corner = 0; corner < 8; ++corner) {
                      const n = [x + x0, y + y0, z + z0].map((v, d) =>
                        Math.min(Math.max(v + ((corner >> d) & 1 ? 2 : -2), 0), f.dim[d] - 1),
                      );
                      if (gpuCell(n[0], n[1], n[2]) < 0) unkeptNeighbours++;
                    }
                  }
                  if (c < 0) continue;
                  compared++;
                  const error = Math.abs(values[c] - sum[i]);
                  // a blob within f32's rounding of the cutoff: in on one side, out on the other
                  if (error > 1e-6 && Math.abs(error - flip) < 1e-5) cutoffFlips++;
                  else valueError = Math.max(valueError, error);
                  if (groups[c] - 1 !== bestAtom[i]) groupMismatches++;
                }
              }
            }

            // the CPU's field: on the same lattice, its cells in kept bricks
            const props = {
              ...DefaultBlobSurfaceProps,
              blobSize: BlobSize,
              method: iterations ? ('clustering' as const) : ('grid' as const),
              clusterIterations: iterations,
              radiusOffset: RadiusOffset,
              resolution,
              shape: sh ? ('sh' as const) : ('ellipsoid' as const),
              shDegree: sh?.degree ?? DefaultBlobSurfaceProps.shDegree,
              shRegularization: sh?.regularization ?? DefaultBlobSurfaceProps.shRegularization,
            };
            const u = units[k];
            const cpu = await computeBlobSurface(SyncRuntimeContext, u, getBoundary(u), radius, props);
            const cmin = Mat4.getTranslation(Vec3(), cpu.transform);
            const offset = [0, 1, 2].map((d) => (cmin[d] - f.min[d]) / resolution);
            for (const o of offset) expect(Math.abs(o - Math.round(o))).toBeLessThan(1e-6);
            const [cx, cy, cz] = cpu.field.space.dimensions as unknown as number[];
            const cpuData = cpu.field.data;
            for (let x = 0; x < cx; ++x) {
              for (let y = 0; y < cy; ++y) {
                for (let z = 0; z < cz; ++z) {
                  if (cpuData[(x * cy + y) * cz + z] < 1e-3) continue;
                  cpuCells++;
                  const [ox, oy, oz] = offset.map(Math.round);
                  expect(gpuCell(x + ox, y + oy, z + oz)).toBeGreaterThanOrEqual(0);
                }
              }
            }
          }
          expect(compared).toBeGreaterThan(minCells);
          expect(cpuCells).toBeGreaterThan(minCells);
          // a spherical-harmonics blob's radius from its terms in f32: within 1e-6, through `exp(-α |d|² / R²)`
          expect(valueError).toBeLessThan(sh ? 1e-4 : 1e-6);
          // the radius's rounding a wider band about the cutoff
          expect(cutoffFlips).toBeLessThan(sh ? 50 : 10);
          expect(unkeptNeighbours).toBe(0);
          expect(missedMax, 'a reference cell not kept').toBeLessThan(2 * Math.exp(-4 * smoothness));
          // the largest of two blobs within f32's rounding: the other's
          expect(groupMismatches).toBeLessThan(sh ? 50 : 10);

          clustering.destroy();
          atoms.destroy();
        } finally {
          plugin.dispose();
        }
      },
      60_000,
    );
  }

  // `fitBlobs`' ellipsoids (the CPU's grouping, then a fit a group): the same blobs in order, their shapes (the radius
  // along each CPU axis: independent of the axes' signs and of the frame of equal semi-axes) and boxes within 5e-3 Å
  // (both solve in f32: a near-zero eigenvalue's rounding, about 1e-7 of the largest, under a square root), the atom
  // nearest the centre the same but within 1e-4 Å of a tie
  for (const iterations of [0, 2]) {
    it(`fits each group's ellipsoid as the CPU's fitBlobs (${iterations ? 'clustering' : 'grid'})`, async () => {
      const { units, atomCount, data, segments } = batch();
      const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 });
      try {
        await plugin.init();
        const compute = plugin.canvas3d!.graphics.compute!;
        await compute.prepareKernels(BlobClusteringKernels);
        const atoms = compute.createBuffer(data.byteLength, 'atoms');
        atoms.write(data);
        const clustering = createBlobClustering(compute);
        const run = clustering.run(atoms, segments, BlobSize, iterations)!;
        const { blobs, blobAtoms } = clustering.fit(RadiusOffset);
        const groupCount = new Uint32Array(await run.groupCount.readAsync())[0];
        const gpu = new Float32Array(await blobs.readAsync(0, groupCount * BlobVec4s * 16));
        const gpuAtoms = new Uint32Array(await blobAtoms.readAsync(0, groupCount * 4));

        const props = {
          ...DefaultBlobSurfaceProps,
          blobSize: BlobSize,
          method: iterations ? ('clustering' as const) : ('grid' as const),
          clusterIterations: iterations,
          radiusOffset: RadiusOffset,
          shape: 'ellipsoid' as const,
        };
        let g = 0;
        let compared = 0;
        let shapeError = 0;
        let boxError = 0;
        for (let k = 0; k < units.length; ++k) {
          const u = units[k];
          const { blobs: cpu } = await fitBlobs(SyncRuntimeContext, u, getBoundary(u), radius, props);
          const { atomStart } = segments[k];
          for (const blob of cpu) {
            while (gpuAtoms[g] === 0xffffffff) g++;
            if (blob.kind !== 'ellipsoid') throw new Error('an ellipsoid');
            const o = g * BlobVec4s * 4;
            for (let d = 0; d < 3; ++d) expect(Math.abs(gpu[o + d] - blob.center[d])).toBeLessThan(1e-3);
            // the shapes: the GPU blob's radius along each of the CPU's axes, 1 / sqrt(uᵀ (Σ w wᵀ) u)
            const axes = [
              [blob.u0, blob.a0],
              [blob.u1, blob.a1],
              [blob.u2, blob.a2],
            ] as const;
            for (const [axis, a] of axes) {
              let q = 0;
              for (let j = 0; j < 3; ++j) {
                const w = gpu.subarray(o + 4 * (j + 1), o + 4 * (j + 1) + 3);
                q += (w[0] * axis[0] + w[1] * axis[1] + w[2] * axis[2]) ** 2;
              }
              shapeError = Math.max(shapeError, Math.abs(1 / Math.sqrt(q) - a));
            }
            // the box at the cutoff (2)
            for (let d = 0; d < 3; ++d) {
              const extent = Math.hypot(...axes.map(([axis, a]) => a * axis[d]));
              boxError = Math.max(boxError, Math.abs(gpu[o + 16 + d] - 2 * extent));
            }
            const atom = gpuAtoms[g] - atomStart;
            if (atom !== blob.atomId) {
              const dist = (t: number) =>
                Math.hypot(u.x[t] - blob.center[0], u.y[t] - blob.center[1], u.z[t] - blob.center[2]);
              expect(dist(atom) - dist(blob.atomId)).toBeLessThan(1e-4);
            }
            g++;
            compared++;
          }
        }
        while (g < groupCount && gpuAtoms[g] === 0xffffffff) g++;
        expect(g).toBe(groupCount);
        expect(compared).toBeGreaterThan(1000);
        expect(shapeError).toBeLessThan(5e-3);
        expect(boxError).toBeLessThan(5e-3);

        clustering.destroy();
        atoms.destroy();
      } finally {
        plugin.dispose();
      }
    }, 60_000);
  }
  // `fitBlobs`' spherical harmonics (the CPU's grouping, then a fit a group, in f64): the same blobs in order, their
  // radii over a spiral of directions (the CPU's coefficients against the GPU's, both clamped as the fill clamps them)
  // within 4e-3 of their largest (the CPU's samples' azimuths by `fastAtan2`, within 1.5e-3 rad: 1e-3 apart at
  // every degree; the GPU's normal equations in f32), the largest radius and the centre alike, the atom
  // nearest the centre the same but within 1e-4 Å of a tie. Quick: the grid's groups at degree 6; medium: the
  // clustering's, degrees 2 and 4 and a light regularization
  for (const [iterations, degree, regularization, options] of [
    [0, 6, 0.05, {}],
    [2, 2, 0.05, { tags: ['medium'] }],
    [2, 4, 0.01, { tags: ['medium'] }],
  ] as const) {
    it(
      `fits each group's spherical harmonics as the CPU's fitBlobs (${iterations ? 'clustering' : 'grid'}, degree ${degree})`,
      options,
      async () => {
        const { units, data, segments } = batch();
        const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 });
        try {
          await plugin.init();
          const compute = plugin.canvas3d!.graphics.compute!;
          await compute.prepareKernels(BlobClusteringKernels);
          const atoms = compute.createBuffer(data.byteLength, 'atoms');
          atoms.write(data);
          const clustering = createBlobClustering(compute);
          const run = clustering.run(atoms, segments, BlobSize, iterations)!;
          const vec4s = getBlobVec4s(degree);
          const fit = clustering.fit(RadiusOffset, { degree, regularization });
          expect(fit.vec4s).toBe(vec4s);
          const groupCount = new Uint32Array(await run.groupCount.readAsync())[0];
          const gpu = new Float32Array(await fit.blobs.readAsync(0, groupCount * vec4s * 16));
          const gpuAtoms = new Uint32Array(await fit.blobAtoms.readAsync(0, groupCount * 4));

          const props = {
            ...DefaultBlobSurfaceProps,
            blobSize: BlobSize,
            method: iterations ? ('clustering' as const) : ('grid' as const),
            clusterIterations: iterations,
            radiusOffset: RadiusOffset,
            shape: 'sh' as const,
            shDegree: degree,
            shRegularization: regularization,
          };
          const K = shTermCount(degree);
          const terms = new Float64Array(K);
          const legendre = new Float64Array(((degree + 1) * (degree + 2)) / 2);
          const norm = getNormFactors(degree);
          const directions = 64;
          let g = 0;
          let compared = 0;
          let radiusError = 0;
          for (let k = 0; k < units.length; ++k) {
            const u = units[k];
            const { blobs: cpu } = await fitBlobs(SyncRuntimeContext, u, getBoundary(u), radius, props);
            const { atomStart } = segments[k];
            for (const blob of cpu) {
              while (gpuAtoms[g] === 0xffffffff) g++;
              if (blob.kind !== 'sh') throw new Error('a spherical-harmonics blob');
              const o = g * vec4s * 4;
              for (let d = 0; d < 3; ++d) expect(Math.abs(gpu[o + d] - blob.center[d])).toBeLessThan(1e-3);
              expect(Math.abs(gpu[o + 3] - blob.maxR)).toBeLessThan(1e-3 * blob.maxR);
              for (let d = 0; d < 3; ++d) expect(gpu[o + 16 + d]).toBeCloseTo(2 * gpu[o + 3], 5);
              const coeffs = gpu.subarray(o + 20, o + 20 + K);
              for (let i = 0; i < directions; ++i) {
                const cosTheta = 1 - (2 * i + 1) / directions;
                const phi = i * Math.PI * (3 - Math.sqrt(5)) - Math.PI * Math.floor((i * (3 - Math.sqrt(5))) / 2);
                const clamp = (r: number) => Math.min(Math.max(r, 1e-3), blob.maxR);
                const a = clamp(reconstructRadius(blob.coeffs, degree, cosTheta, phi, terms, legendre, norm));
                const b = clamp(reconstructRadius(coeffs, degree, cosTheta, phi, terms, legendre, norm));
                radiusError = Math.max(radiusError, Math.abs(a - b) / blob.maxR);
              }
              const atom = gpuAtoms[g] - atomStart;
              if (atom !== blob.atomId) {
                const dist = (t: number) =>
                  Math.hypot(u.x[t] - blob.center[0], u.y[t] - blob.center[1], u.z[t] - blob.center[2]);
                expect(dist(atom) - dist(blob.atomId)).toBeLessThan(1e-4);
              }
              g++;
              compared++;
            }
          }
          while (g < groupCount && gpuAtoms[g] === 0xffffffff) g++;
          expect(g).toBe(groupCount);
          expect(compared).toBeGreaterThan(1000);
          expect(radiusError).toBeLessThan(4e-3);

          clustering.destroy();
          atoms.destroy();
        } finally {
          plugin.dispose();
        }
      },
      60_000,
    );
  }
});
