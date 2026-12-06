/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it, vi } from 'vitest';
import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { Sphere3D } from '@molstar/core/math/geometry';
import { getBoundary } from '@molstar/core/math/geometry/boundary';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { isDebugMode, setDebugMode } from '@molstar/core/util/debug';
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { computeMarchingCubesMesh } from '@molstar/graphics/geo/util/marching-cubes/algorithm';
import {
  type BlobDensityProps,
  checkBlobSurfaceBoundingSphere,
  computePositionBlobSurface,
  DefaultBlobDensityProps,
  getBlobSurfaceBoundingSphere,
} from '../blob-surface.js';

/** `count` atoms in a ball about 3 Å apart (a spiral), at `center` */
function ball(count: number, center: Vec3, out: number[][]) {
  const radius = 3 * Math.cbrt(count);
  for (let i = 0; i < count; ++i) {
    const r = radius * Math.cbrt((i + 0.5) / count);
    const z = 1 - (2 * (i + 0.5)) / count;
    const a = i * 2.399963;
    const h = Math.sqrt(1 - z * z);
    out.push([center[0] + r * h * Math.cos(a), center[1] + r * h * Math.sin(a), center[2] + r * z]);
  }
  return out;
}

/** Pairs of atoms `gap` apart, scattered on a sphere of radius 40: a sparse unit's blobs of two atoms */
function pairs(count: number, gap: number) {
  const out: number[][] = [];
  for (let i = 0; i < count; ++i) {
    const z = 1 - (2 * (i + 0.5)) / count;
    const a = i * 2.399963;
    const h = Math.sqrt(1 - z * z);
    const c = Vec3.create(40 * h * Math.cos(a), 40 * h * Math.sin(a), 40 * z);
    const d = Vec3.normalize(Vec3(), Vec3.create(Math.cos(3 * a), Math.sin(3 * a), z));
    out.push([...Vec3.scaleAndAdd(Vec3(), c, d, gap / 2)], [...Vec3.scaleAndAdd(Vec3(), c, d, -gap / 2)]);
  }
  return out;
}

/** The blob surface of `atoms` (radius 1.7) on the CPU, its sphere (`getBlobSurfaceBoundingSphere`), its vertices */
async function surface(atoms: number[][], props: Partial<BlobDensityProps>) {
  const position = {
    indices: OrderedSet.ofBounds(0, atoms.length),
    x: atoms.map((p) => p[0]),
    y: atoms.map((p) => p[1]),
    z: atoms.map((p) => p[2]),
  };
  const boundary = getBoundary(position);
  const p = { ...DefaultBlobDensityProps, ...props } as BlobDensityProps;
  const data = await computePositionBlobSurface(position, boundary, () => 1.7, p).run();
  const isoLevel = Math.exp(-p.smoothness) / data.radiusFactor;
  const mesh = await computeMarchingCubesMesh({ isoLevel, scalarField: data.field, idField: data.idField }).run();
  Mesh.transform(mesh, data.transform);
  const sphere = getBlobSurfaceBoundingSphere(Sphere3D(), boundary.sphere, data.maxAtomRadius, p, data.resolution);
  return { mesh, sphere, boundary: boundary.sphere, maxAtomRadius: data.maxAtomRadius };
}

/** The farthest of the mesh's vertices from the sphere's centre */
function farthest(mesh: Mesh, sphere: Sphere3D) {
  const v = mesh.vertexBuffer.ref.value;
  let max = 0;
  for (let i = 0; i < mesh.vertexCount; ++i) {
    max = Math.max(
      max,
      Math.hypot(v[3 * i] - sphere.center[0], v[3 * i + 1] - sphere.center[1], v[3 * i + 2] - sphere.center[2]),
    );
  }
  return max;
}

const Clustering = { name: 'clustering', params: { iterations: 1 } } as const;
const Grid = { name: 'grid', params: {} } as const;
const Sh6 = { name: 'sphericalHarmonics', params: { degree: 6, regularization: 0.05 } } as const;

describe('getBlobSurfaceBoundingSphere', () => {
  it('bounds a unit of one blob by its atoms, not twice its size (the defaults)', async () => {
    const { mesh, sphere, boundary, maxAtomRadius } = await surface(ball(300, Vec3(), []), {});
    expect(mesh.vertexCount).toBeGreaterThan(0);
    expect(maxAtomRadius).toBe(1.7);
    expect(farthest(mesh, sphere)).toBeLessThanOrEqual(sphere.radius);
    // the atoms' radius by the overlapping blobs' reach and a blob size's fifth past them, not the blob's semi-axis
    // (about the ball's radius)
    const { smoothness } = DefaultBlobDensityProps;
    const reach = Math.min(2, Math.sqrt(1 + Math.log(8) / smoothness));
    expect(sphere.radius - boundary.radius).toBeCloseTo(reach * 1.7 + 0.2 * 30, 5);
  });

  for (const [name, atoms, props] of [
    [
      'several blobs, spherical harmonics of degree 6',
      ball(300, Vec3.create(-20, 0, 0), ball(200, Vec3.create(25, 5, 0), [])),
      { blobShape: Sh6, blobSize: 10 },
    ],
    [
      'several blobs, a radius offset, smoothness 3',
      ball(300, Vec3.create(-20, 0, 0), ball(200, Vec3.create(25, 5, 0), [])),
      { blobMethod: Grid, blobSize: 10, radiusOffset: 3, smoothness: 3 },
    ],
    // a large radius offset at a small blob size: overlapping blobs reach past each one's own extent
    ...([1, 1.5] as const).map(
      (smoothness) =>
        [
          `a large radius offset, smoothness ${smoothness}`,
          ball(2000, Vec3(), []),
          { blobMethod: Grid, blobSize: 8, radiusOffset: 10, smoothness },
        ] as const,
    ),
    // the measured worst: blobs of two atoms overshoot them (a semi-axis of sqrt(3) times their half-distance)
    [
      'a sparse unit of two-atom blobs, a fine grid',
      pairs(12, 8),
      { blobMethod: Clustering, adjustResolution: false, resolution: 1 },
    ],
    [
      'a single atom, a fine grid',
      [[1, 2, 3]],
      { blobMethod: Clustering, smoothness: 3, adjustResolution: false, resolution: 0.5 },
    ],
  ] as const) {
    it(`bounds every vertex of the CPU's surface: ${name}`, async () => {
      const { mesh, sphere } = await surface(atoms as number[][], props as Partial<BlobDensityProps>);
      expect(mesh.vertexCount).toBeGreaterThan(0);
      expect(farthest(mesh, sphere)).toBeLessThanOrEqual(sphere.radius);
    });
  }

  it('logs a vertex past the sphere in debug mode only', () => {
    const sphere = Sphere3D.create(Vec3.create(0, 0, 0), 2);
    const warn = vi.spyOn(console, 'warn').mockImplementation(() => {});
    const debug = isDebugMode;
    try {
      setDebugMode(false);
      checkBlobSurfaceBoundingSphere([3, 0, 0], 1, sphere);
      expect(warn).not.toHaveBeenCalled();
      setDebugMode(true);
      checkBlobSurfaceBoundingSphere([1, 0, 0, 0, 1.5, 0], 2, sphere);
      expect(warn).not.toHaveBeenCalled();
      checkBlobSurfaceBoundingSphere([1, 0, 0, 0, 0, 2.5], 2, sphere);
      expect(warn).toHaveBeenCalledWith('blob surface: a vertex 0.50 Å past its bounding sphere');
    } finally {
      setDebugMode(debug);
      warn.mockRestore();
    }
  });
});
