/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Mat4, Tensor, Vec3 } from '@molstar/core/math/linear-algebra';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CustomProperties } from '@molstar/model/model/custom-property';
import { type Grid, Volume } from '@molstar/model/model/volume';
import type { Mesh } from '../../../geo/geometry/mesh/mesh.js';
import { createVolumeIsosurfaceMesh, IsosurfaceMeshParams, type VolumeIsosurfaceProps } from '../isosurface.js';
import { createVolumeLevelMesh, getVolumeLevels, getVolumeRegion } from '../levels.js';

const Spacing = 1.5;

/** Values of `f` at n³ points, `Spacing` apart, the header's mean and sigma `stats` */
function createVolume(n: number, f: (x: number, y: number, z: number) => number, periodic = false): Volume {
  const space = Tensor.Space([n, n, n], [2, 1, 0], Float32Array);
  const data = space.create();
  for (let k = 0; k < n; k++) {
    for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) space.set(data, i, j, k, f(i, j, k));
  }
  return {
    grid: {
      transform: { kind: 'matrix', matrix: Mat4.fromScaling(Mat4(), Vec3.create(Spacing, Spacing, Spacing)) },
      cells: Tensor.create(space, data),
      stats: { min: -1, max: 1, mean: 0, sigma: 1 },
      periodicity: periodic ? 'xyz' : 'none',
    } satisfies Grid,
    instances: [{ transform: Mat4.identity() }],
    sourceData: { kind: 'test', name: 'test', data: {} } as any,
    customProperties: new CustomProperties(),
    _propertyData: Object.create(null),
    _localPropertyData: Object.create(null),
  };
}

const ctx = { runtime: SyncRuntimeContext } as any;
const theme = {} as any;
const getProps = (value: number, props: Partial<VolumeIsosurfaceProps> = {}): VolumeIsosurfaceProps => ({
  ...PD.getDefaultValues(IsosurfaceMeshParams),
  isoValue: Volume.IsoValue.absolute(value),
  wrap: 'off',
  ...props,
});

/** What a closed mesh covers of a view, the mean of all directions: a quarter of its area where it is convex */
function getArea(mesh: Mesh) {
  const v = mesh.vertexBuffer.ref.value;
  const e = mesh.indexBuffer.ref.value;
  const [a, b, c] = [Vec3(), Vec3(), Vec3()];
  let area = 0;
  for (let i = 0; i < mesh.triangleCount * 3; i += 3) {
    Vec3.fromArray(a, v, e[i] * 3);
    Vec3.fromArray(b, v, e[i + 1] * 3);
    Vec3.fromArray(c, v, e[i + 2] * 3);
    area += Vec3.magnitude(Vec3.cross(b, Vec3.sub(b, b, a), Vec3.sub(c, c, a))) / 2;
  }
  return area;
}

function getBounds(mesh: Mesh) {
  const v = mesh.vertexBuffer.ref.value;
  const min = [Infinity, Infinity, Infinity];
  const max = [-Infinity, -Infinity, -Infinity];
  for (let i = 0; i < mesh.vertexCount * 3; ++i) {
    min[i % 3] = Math.min(min[i % 3], v[i]);
    max[i % 3] = Math.max(max[i % 3], v[i]);
  }
  return { min, max };
}

describe('the levels of a volume', () => {
  const ball = (r: number, sign = 1) =>
    createVolume(64, (x, y, z) => sign * (r - Math.hypot(x - 30, y - 34, z - 28)) * 0.1);

  it('are grids of twice the step each, their cells in Å', () => {
    const { grids, cells, periodic } = getVolumeLevels(ball(18), 'off');
    expect(periodic).toBe(false);
    expect(cells[0]).toBeCloseTo(Spacing, 5);
    for (let j = 1; j < grids.length; ++j) expect(cells[j] / cells[j - 1]).toBeCloseTo(2, 0);
    // the same object asked for again
    const volume = ball(18);
    expect(getVolumeLevels(volume, 'off')).toBe(getVolumeLevels(volume, 'off'));
  });

  for (const sign of [1, -1]) {
    it(`have surfaces of one size and place, ${sign > 0 ? 'above' : 'below'} a value`, async () => {
      const volume = ball(18, sign);
      const props = getProps(sign * 0.2);
      const finest = await createVolumeLevelMesh(ctx, volume, 0, theme, props);
      const reference = await createVolumeIsosurfaceMesh(ctx, volume, 0, theme, props);
      expect(finest.triangleCount).toBe(reference.triangleCount);
      const { cells } = getVolumeLevels(volume, 'off');
      let triangles = finest.triangleCount;
      for (let j = 1; j < cells.length; ++j) {
        const mesh = await createVolumeLevelMesh(ctx, volume, j, theme, props);
        expect(mesh.triangleCount).toBeLessThan(triangles / 2.5);
        triangles = mesh.triangleCount;
        const share = getArea(mesh) / getArea(finest);
        expect(share).toBeGreaterThan(j < 3 ? 0.93 : 0.8);
        expect(share).toBeLessThan(j < 3 ? 1.07 : 1.2);
        const a = getBounds(finest);
        const b = getBounds(mesh);
        for (let k = 0; k < 3; ++k) {
          expect(Math.abs(a.min[k] - b.min[k])).toBeLessThan(cells[j]);
          expect(Math.abs(a.max[k] - b.max[k])).toBeLessThan(cells[j]);
        }
      }
    });
  }

  it('go on around the cell of a crystal', async () => {
    const n = 32;
    const w = (2 * Math.PI) / n;
    const volume = createVolume(n, (x, y, z) => Math.cos(x * w) + Math.cos(y * w) + Math.cos(z * w), true);
    const props = getProps(0.5, { wrap: 'auto' });
    expect(getVolumeLevels(volume, 'auto').periodic).toBe(true);
    const finest = await createVolumeLevelMesh(ctx, volume, 0, theme, props);
    for (let j = 1; j < getVolumeLevels(volume, 'auto').grids.length; ++j) {
      const mesh = await createVolumeLevelMesh(ctx, volume, j, theme, props);
      const { min, max } = getBounds(mesh);
      // a corner's part of the surface at each side of the cell
      for (let k = 0; k < 3; ++k) {
        expect(min[k]).toBeCloseTo(0, 3);
        expect(max[k]).toBeCloseTo(n * Spacing, 3);
      }
      expect(getArea(mesh) / getArea(finest)).toBeGreaterThan(0.9);
      expect(getArea(mesh) / getArea(finest)).toBeLessThan(1.1);
    }
  });

  it('keep peaks that are averaged away at one value for all', async () => {
    // a lattice of small peaks: a coarser grid's points are all far below the value
    const volume = createVolume(64, (x, y, z) => (x % 6 === 3 && y % 6 === 3 && z % 6 === 3 ? 1 : 0));
    const mesh = await createVolumeLevelMesh(ctx, volume, 2, theme, getProps(0.5));
    expect(mesh.triangleCount).toBeGreaterThan(0);
  });

  for (const [name, sign, offset] of [
    ['the dark part of values all positive', -1, 9],
    ['the bright part of values all negative', 1, -9],
  ] as const) {
    it(`are of ${name}`, async () => {
      const volume = createVolume(64, (x, y, z) => sign * (18 - Math.hypot(x - 30, y - 34, z - 28)) * 0.1 + offset);
      const props = getProps(sign * 0.2 + offset);
      expect(getVolumeRegion(volume, props).reach).toBeCloseTo(16 * Spacing, 0);
      const finest = await createVolumeLevelMesh(ctx, volume, 0, theme, props);
      for (let j = 1; j < getVolumeLevels(volume, 'off').grids.length; ++j) {
        const mesh = await createVolumeLevelMesh(ctx, volume, j, theme, props);
        expect(getArea(mesh) / getArea(finest)).toBeGreaterThan(0.8);
        expect(getArea(mesh) / getArea(finest)).toBeLessThan(1.2);
      }
    });
  }

  it('are of the values that are numbers', async () => {
    const f = (x: number, y: number, z: number) => (18 - Math.hypot(x - 30, y - 34, z - 28)) * 0.1;
    const whole = createVolume(64, f);
    const masked = createVolume(64, (x, y, z) => (x > 58 && y < 4 ? NaN : f(x, y, z)));
    for (const j of [1, 2, 3]) {
      const [a, b] = [
        await createVolumeLevelMesh(ctx, whole, j, theme, getProps(0.2)),
        await createVolumeLevelMesh(ctx, masked, j, theme, getProps(0.2)),
      ];
      expect(getArea(b) / getArea(a)).toBeGreaterThan(0.97);
      expect(getArea(b) / getArea(a)).toBeLessThan(1.03);
    }
  });

  it('have what they enclose measured once a value', () => {
    const volume = ball(18);
    const region = getVolumeRegion(volume, getProps(0.2));
    // as those of other representations are measured
    for (const value of [0.3, 0.5]) getVolumeRegion(volume, getProps(value));
    expect(getVolumeRegion(volume, getProps(0.2))).toBe(region);
    expect(getVolumeRegion(volume, getProps(0.4)).reach).toBeLessThan(region.reach);
    [30, 34, 28].forEach((v, k) => {
      expect(region.octahedron.origin[k]).toBeCloseTo(v * Spacing, 3);
    });
    expect(region.reach).toBeCloseTo(16 * Spacing, 0);
  });
});
