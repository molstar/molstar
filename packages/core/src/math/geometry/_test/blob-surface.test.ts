/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { isBounded, itWithin } from '@molstar/test-harness/timing';
import { getFastBoundary } from '../boundary.js';
import type { PositionData } from '../common.js';
import {
  computeBlobSurface,
  DefaultBlobSurfaceProps,
  type BlobSurfaceProps,
  fitBlobs,
  getBlobGridLayout,
} from '../blob-surface.js';
import { Box3D } from '../primitives/box3d.js';
import { Mat4 } from '../../linear-algebra/3d/mat4.js';
import { Vec3 } from '../../linear-algebra/3d/vec3.js';

/** a protein-like chain: a seeded random walk of 3.8 Å steps folding back on itself */
function chain(n: number): PositionData {
  let s = 12345;
  const random = () => {
    s = (Math.imul(s, 1664525) + 1013904223) >>> 0;
    return s / 4294967296;
  };
  const x = new Float32Array(n),
    y = new Float32Array(n),
    z = new Float32Array(n);
  const d = Vec3.create(1, 0, 0);
  for (let i = 1; i < n; ++i) {
    Vec3.add(d, d, Vec3.create(random() - 0.5, random() - 0.5, random() - 0.5));
    // pull back towards the origin so the chain stays compact
    Vec3.scaleAndAdd(d, d, Vec3.create(x[i - 1], y[i - 1], z[i - 1]), -0.004);
    Vec3.normalize(d, d);
    x[i] = x[i - 1] + 3.8 * d[0];
    y[i] = y[i - 1] + 3.8 * d[1];
    z[i] = z[i - 1] + 3.8 * d[2];
  }
  return { x, y, z, indices: OrderedSet.ofBounds(0, n) };
}

const position = chain(3000);
const boundary = getFastBoundary(position);
const radius = () => 1.7;

function compute(method: BlobSurfaceProps['method'], clusterIterations: number) {
  return computeBlobSurface(SyncRuntimeContext, position, boundary, radius, {
    ...DefaultBlobSurfaceProps,
    blobSize: 20,
    method,
    clusterIterations,
  });
}

/** each method's surface, computed once for the file */
const computed = new Map<string, ReturnType<typeof compute>>();
function computeOnce(method: BlobSurfaceProps['method'], clusterIterations: number) {
  const key = `${method}@${clusterIterations}`;
  let r = computed.get(key);
  if (!r) computed.set(key, (r = compute(method, clusterIterations)));
  return r;
}

function blobCount(idField: { data: ArrayLike<number> }) {
  const ids = new Set<number>();
  for (let i = 0; i < idField.data.length; ++i) if (idField.data[i] >= 0) ids.add(idField.data[i]);
  return ids.size;
}

describe('computeBlobSurface', () => {
  for (const [method, iterations] of [
    ['grid', 0],
    ['clustering', 1],
    ['emeans', 2],
  ] as const) {
    // a blob is a fitted ellipsoid, not a union of atom spheres: an outlying atom of a group can fall
    // just outside it (about 4% here, for all three methods)
    it(`${method}: atoms are inside the surface and the blobs stay near blobSize`, async () => {
      const { field, transform, maxRadius } = await computeOnce(method, iterations);
      const isoLevel = Math.exp(-DefaultBlobSurfaceProps.smoothness);
      const inv = Mat4.invert(Mat4(), transform);
      const [nx, ny, nz] = field.space.dimensions as number[];
      const p = Vec3();
      let inside = 0,
        outsideGrid = 0;
      for (let i = 0; i < position.x.length; ++i) {
        Vec3.transformMat4(p, Vec3.set(p, position.x[i], position.y[i], position.z[i]), inv);
        const gx = Math.round(p[0]),
          gy = Math.round(p[1]),
          gz = Math.round(p[2]);
        if (!(gx >= 0 && gy >= 0 && gz >= 0 && gx < nx && gy < ny && gz < nz)) {
          outsideGrid++;
          continue;
        }
        if (field.space.get(field.data, gx, gy, gz) > isoLevel) inside++;
      }
      // counted, not an `expect` an atom (3000 of them cost most of the test)
      expect(outsideGrid).toBe(0);
      expect(inside / position.x.length).toBeGreaterThan(0.9);
      // a blob of a stale cluster label (atoms far apart in one group) would be far larger
      expect(maxRadius).toBeLessThan(2 * 20);
    });
  }

  it('a NaN atom is left out: every method finishes with a finite field', async () => {
    const x = Float32Array.from(position.x);
    x[100] = Number.NaN;
    const withNaN = { ...position, x };
    for (const [method, clusterIterations] of [
      ['grid', 0],
      ['clustering', 2],
      ['emeans', 2],
    ] as const) {
      const { field } = await computeBlobSurface(SyncRuntimeContext, withNaN, boundary, radius, {
        ...DefaultBlobSurfaceProps,
        blobSize: 20,
        method,
        clusterIterations,
      });
      let finite = true;
      for (let i = 0; i < field.data.length; ++i) if (!Number.isFinite(field.data[i])) finite = false;
      expect(finite).toBe(true);
    }
  });

  it('a blob size of 0 is taken as unset by the clustering, also for a flat structure', async () => {
    const n = 400;
    const flat = {
      x: new Float32Array(n),
      y: new Float32Array(n),
      z: new Float32Array(n),
      indices: OrderedSet.ofBounds(0, n),
    };
    for (let i = 0; i < n; ++i) {
      flat.x[i] = (i % 20) * 3.8;
      flat.y[i] = Math.floor(i / 20) * 3.8;
    }
    const { field } = await computeBlobSurface(SyncRuntimeContext, flat, getFastBoundary(flat), radius, {
      ...DefaultBlobSurfaceProps,
      blobSize: 0,
      method: 'clustering',
      clusterIterations: 1,
    });
    expect(field.data.length).toBeGreaterThan(0);
  });

  it('emeans is deterministic', async () => {
    const a = await computeOnce('emeans', 2);
    const b = await compute('emeans', 2);
    // counted, not `toEqual`: a deep comparison of the whole grids takes a third of a second
    expect(b.field.data.length).toBe(a.field.data.length);
    let differ = 0;
    for (let i = 0; i < a.field.data.length; ++i) {
      if (a.field.data[i] !== b.field.data[i] || a.idField.data[i] !== b.idField.data[i]) differ++;
    }
    expect(differ).toBe(0);
  });

  it('clustering and emeans keep the grid seeds (no blob is lost or added)', async () => {
    // at most the grid's groups by construction (the seeds); a lost blob would show as fewer (all
    // three methods keep every one on this chain)
    const grid = blobCount((await computeOnce('grid', 0)).idField);
    for (const count of [
      blobCount((await computeOnce('clustering', 1)).idField),
      blobCount((await computeOnce('emeans', 2)).idField),
    ]) {
      expect(count).toBeLessThanOrEqual(grid);
      expect(count).toBeGreaterThanOrEqual(Math.floor(0.95 * grid));
    }
  });
});

/** the cases a bound guards: the default, and the spherical-harmonics shape */
const TimedCases: [string, Partial<BlobSurfaceProps>, number][] = [
  ['grid', { method: 'grid' }, 40],
  ['clustering (default)', { method: 'clustering', clusterIterations: 1 }, 150],
  ['emeans', { method: 'emeans', clusterIterations: 2 }, 300],
  [
    'clustering, spherical harmonics of degree 4',
    { method: 'clustering', clusterIterations: 1, shape: 'sh', shDegree: 4 },
    500,
  ],
];

describe('computeBlobSurface time', () => {
  // the heavy lane times 200k atoms, bounds about three times the measured (10, 45, 90 and 160 ms);
  // the quick lane runs the same cases unbounded on an 800-atom chain
  const small = { position: chain(800), boundary: undefined as unknown as ReturnType<typeof getFastBoundary> };
  small.boundary = getFastBoundary(small.position);
  const large = {
    position: undefined as PositionData | undefined,
    boundary: undefined as ReturnType<typeof getFastBoundary> | undefined,
  };
  for (const [name, props, ms] of TimedCases) {
    itWithin(
      name,
      async (within) => {
        let p = small.position,
          b = small.boundary;
        if (isBounded(within)) {
          large.position ??= chain(200_000);
          large.boundary ??= getFastBoundary(large.position);
          p = large.position;
          b = large.boundary;
        }
        const run = () =>
          computeBlobSurface(SyncRuntimeContext, p, b, radius, {
            ...DefaultBlobSurfaceProps,
            blobSize: 30,
            resolution: 5.2,
            ...props,
          });
        if (isBounded(within)) await run(); // warm up
        const { field } = await within(ms, run);
        expect(field.data.length).toBeGreaterThan(0);
      },
      60_000,
    );
  }
});

describe('getBlobGridLayout', () => {
  it('lays a grid holding the box and a cell beyond on the world lattice, the same points for a larger box', () => {
    const resolution = 0.7;
    const box = Box3D.create(Vec3.create(-3.21, 10.05, 0.4), Vec3.create(5.5, 12, 0.41));
    const { min, dim } = getBlobGridLayout(box, resolution);
    const larger = getBlobGridLayout(Box3D.create(Vec3.create(-20, 3, -9), Vec3.create(30, 40, 9)), resolution);
    for (let d = 0; d < 3; ++d) {
      // a multiple of the resolution
      const first = min[d] / resolution;
      expect(Math.abs(first - Math.round(first))).toBeLessThan(1e-9);
      expect(min[d]).toBeLessThanOrEqual(box.min[d] - resolution);
      expect(min[d] + (dim[d] - 1) * resolution).toBeGreaterThanOrEqual(box.max[d] + resolution - 1e-9);
      // the larger grid's points include the smaller's: an integer offset
      const offset = (min[d] - larger.min[d]) / resolution;
      expect(Math.abs(offset - Math.round(offset))).toBeLessThan(1e-9);
    }
  });

  it("samples the field on the world lattice: a structure shifted by under a cell has its grid's origin", async () => {
    const p = chain(300);
    const props = { ...DefaultBlobSurfaceProps, resolution: 1.5 };
    const a = await computeBlobSurface(SyncRuntimeContext, p, getFastBoundary(p), () => 1.5, props);
    const shift = 0.2;
    const q = { ...p, x: p.x.map((x) => x + shift) };
    const b = await computeBlobSurface(SyncRuntimeContext, q, getFastBoundary(q), () => 1.5, props);
    const ta = Mat4.getTranslation(Vec3(), a.transform);
    const tb = Mat4.getTranslation(Vec3(), b.transform);
    for (let d = 0; d < 3; ++d) {
      const first = ta[d] / props.resolution;
      expect(Math.abs(first - Math.round(first))).toBeLessThan(1e-9);
    }
    // the shift moves the blobs, not the lattice: the same origin unless the box crossed a lattice line
    expect(Math.abs(tb[0] - ta[0]) % props.resolution).toBeLessThan(1e-9);
  });
});

describe('fitBlobs', () => {
  // two atoms: one axis along them, the two degenerate ones completing an orthonormal frame (not fixed world axes),
  // so the ellipsoid is round about the atoms' line wherever it points
  it('completes the frame of collinear atoms orthonormally', async () => {
    const p: PositionData = {
      x: Float32Array.of(0, 2),
      y: Float32Array.of(0, 2),
      z: Float32Array.of(0, 1),
      indices: OrderedSet.ofBounds(0, 2),
    };
    const props = { ...DefaultBlobSurfaceProps, method: 'grid' as const, blobSize: 30 };
    const { blobs } = await fitBlobs(SyncRuntimeContext, p, getFastBoundary(p), () => 1.5, props);
    expect(blobs.length).toBe(1);
    const blob = blobs[0];
    if (blob.kind !== 'ellipsoid') throw new Error('an ellipsoid');
    const { u0, u1, u2 } = blob;
    for (const [a, b] of [
      [u0, u1],
      [u0, u2],
      [u1, u2],
    ]) {
      expect(Math.abs(Vec3.dot(a, b))).toBeLessThan(1e-5);
    }
    for (const u of [u0, u1, u2]) expect(Vec3.magnitude(u)).toBeCloseTo(1, 5);
    expect(Math.abs(Vec3.dot(u0, Vec3.normalize(Vec3(), Vec3.create(2, 2, 1))))).toBeCloseTo(1, 5);
    expect(blob.a1).toBeCloseTo(blob.a2, 3);
  });
});
