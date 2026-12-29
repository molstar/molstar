/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it, vi } from 'vitest';
import { OrderedSet, SortedArray } from '@molstar/core/data/int';
import { CustomProperties } from '@molstar/model/model/custom-property';
import {
  getParticleTransforms,
  Particle,
  type ParticleList,
  ParticleValues,
} from '@molstar/model/model/particles/particle-list';
import { type InstancePoses, InstanceTransforms } from '@molstar/core/math/geometry/instance-transforms';
import { calculateTransformDataBoundingSphere } from '@molstar/graphics/gl/renderable/util';
import { getObjectTransforms } from '@molstar/graphics/gl/transform-parts';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { Sphere3D } from '@molstar/core/math/geometry';
import { Mat4, Quat, Vec3 } from '@molstar/core/math/linear-algebra';
import { CylindersBuilder } from '@molstar/graphics/geo/geometry/cylinders/cylinders-builder';
import { Cylinders } from '@molstar/graphics/geo/geometry/cylinders/cylinders';
import { TextureMesh } from '@molstar/graphics/geo/geometry/texture-mesh/texture-mesh';
import {
  createTargetParticleTransform,
  getTargetCellSize,
  getTargetGpuCulling,
  isPosesGeometry,
  isTargetCulledOnGpu,
} from '../target/particle-transform.js';
import { isTargetOccluderOff } from '../target/common.js';
import { targetGeometryPropsChanged } from '../target/geometry.js';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { ParticleTarget, ParticleTargetProps } from '@molstar/model/model/particles/particle-list';
import { ParticleTargetStructureParams } from '../target/params.js';
import {
  moveTransformData,
  type TransformData,
  updateTransformData,
} from '@molstar/graphics/geo/geometry/transform-data';

function createTestParticles(): ParticleList {
  return {
    count: 3,
    keys: new Int32Array([0, 1, 2]),
    targets: new Int32Array(3),
    targetInfo: new Map([[0, {}]]),
    coordinates: new Float32Array([1, 2, 3, 4, 5, 6, 7, 8, 9]),
    radii: new Float32Array([2, 3, 4]),
    getParticleLabel: (index) => `${index}`,
    sourceData: { kind: 'test', name: 'test', data: {} },
    customProperties: new CustomProperties(),
    _propertyData: Object.create(null),
  };
}

/** the transforms in the instances' order: `transform` kept as the grid's one copy, its rows' instances `aInstance` */
function instanceOrder(data: TransformData) {
  const rows = data.transform.ref.value;
  const n = data.instanceCount.ref.value;
  if (rows !== data.aTransform.ref.value) return rows.subarray(0, n * 16);
  const out = new Float32Array(n * 16);
  const instances = data.aInstance.ref.value;
  for (let i = 0; i < n; ++i) out.set(rows.subarray(i * 16, i * 16 + 16), instances[i] * 16);
  return out;
}

const sphereAtOrigin = Sphere3D.create(Vec3.create(0, 0, 0), 1);
const sphereOffCenter = Sphere3D.create(Vec3.create(10, 20, 30), 1);

// a target spread over the scene: its grid's cells grown to hold a few instances each, not one each
describe('isTargetOccluderOff', () => {
  it('turns the occluder grid off as asked only, on with clip objects (its rays skip what they cut away)', () => {
    const structure = { type: 'spacefill' };
    expect(isTargetOccluderOff({ occluder: 'auto', structure })).toBe(false);
    expect(isTargetOccluderOff({ occluder: 'compute', structure })).toBe(false);
    expect(isTargetOccluderOff({ occluder: 'off', structure })).toBe(true);
  });
  it("has none of a cartoon or a ball & stick: they hide less than their atoms' densities", () => {
    expect(isTargetOccluderOff({ occluder: 'auto', structure: { type: 'cartoon' } })).toBe(true);
    expect(isTargetOccluderOff({ occluder: 'auto', structure: { type: 'ball-and-stick' } })).toBe(true);
    expect(isTargetOccluderOff({ occluder: 'compute', structure: { type: 'cartoon' } })).toBe(true);
  });
});

describe('getTargetCellSize', () => {
  const box = (side: number) => [Vec3.create(0, 0, 0), Vec3.create(side, side, side)] as const;
  it('keeps the cell size of dense and of small targets', () => {
    // 10,000 instances in 400 Å: 1,250 a 200 Å cell
    expect(getTargetCellSize(200, 10_000, ...box(400))).toBe(200);
    // a few instances, however spread
    expect(getTargetCellSize(200, 32, ...box(40_000))).toBe(200);
  });
  it('grows the cells of sparse targets to about 32 instances each', () => {
    // 5,000 instances over 40,000 Å: 0.6 a 200 Å cell
    const size = getTargetCellSize(200, 5_000, ...box(40_000));
    expect(size).toBeGreaterThan(200);
    expect((5_000 * size ** 3) / 40_000 ** 3).toBeCloseTo(32, 5);
  });
  it('counts a flat box as one cell deep', () => {
    const size = getTargetCellSize(200, 5_000, Vec3.create(0, 0, 0), Vec3.create(40_000, 40_000, 0));
    expect((5_000 * size ** 3) / (40_000 * 40_000 * 200)).toBeCloseTo(32, 5);
  });
});

// the merge's rule ahead: only where the GPU can cull
describe('isTargetCulledOnGpu', () => {
  const particles = { count: 10_000_000, targetInfo: new Map([[0, {}]]) } as unknown as ParticleList;
  it('is false without a GPU culler', () => {
    expect(isTargetCulledOnGpu(particles, { gpuCulling: true } as never, undefined)).toBe(false);
  });

  it("culls a few copies' tubes on the GPU too, unless off, the CPU drawing a grid's cell whole", () => {
    const graphics = {
      capabilities: { indirectInstanceRanges: true },
      compute: { isKernelSupported: () => true },
    } as unknown as GraphicsContext;
    const few = { ...particles, count: 100 } as unknown as ParticleList;
    const props = (gpuCulling: boolean | 'auto') => ({ gpuCulling, lodPixelSize: 0 }) as never;
    expect(isTargetCulledOnGpu(few, props('auto'), graphics, 'tubes')).toBe(true);
    expect(isTargetCulledOnGpu(few, props(false), graphics, 'tubes')).toBe(false);
    expect(isTargetCulledOnGpu(few, props('auto'), graphics, 'spheres')).toBe(false);
    expect(isTargetCulledOnGpu(particles, props('auto'), graphics, 'spheres')).toBe(true);
    // the merged object's as its members'
    expect(getTargetGpuCulling('tubes', 'auto')).toBe(true);
    expect(getTargetGpuCulling('tubes', false)).toBe(false);
    expect(getTargetGpuCulling('mesh', 'auto')).toBe('auto');
  });
});

describe('createTargetParticleTransform', () => {
  it('places each particle (contiguous indices, origin-centered geometry)', () => {
    const particles = createTestParticles();
    const data = createTargetParticleTransform(particles, OrderedSet.ofBounds(0, 3), sphereAtOrigin, 100, 1000, false);
    const t = instanceOrder(data);

    expect(data.instanceCount.ref.value).toBe(3);
    for (let i = 0; i < 3; ++i) {
      // identity basis
      expect(t[i * 16 + 0]).toBe(1);
      expect(t[i * 16 + 5]).toBe(1);
      expect(t[i * 16 + 10]).toBe(1);
      expect(t[i * 16 + 15]).toBe(1);
      // translation = particle position
      expect(t[i * 16 + 12]).toBe(particles.coordinates[i * 3 + 0]);
      expect(t[i * 16 + 13]).toBe(particles.coordinates[i * 3 + 1]);
      expect(t[i * 16 + 14]).toBe(particles.coordinates[i * 3 + 2]);
    }
  });

  it('subtracts the geometry center from the translation', () => {
    const particles = createTestParticles();
    const data = createTargetParticleTransform(particles, OrderedSet.ofBounds(0, 3), sphereOffCenter, 100, 1000, false);
    const t = instanceOrder(data);

    for (let i = 0; i < 3; ++i) {
      expect(t[i * 16 + 12]).toBe(particles.coordinates[i * 3 + 0] - 10);
      expect(t[i * 16 + 13]).toBe(particles.coordinates[i * 3 + 1] - 20);
      expect(t[i * 16 + 14]).toBe(particles.coordinates[i * 3 + 2] - 30);
    }
  });

  it('subtracts the given center instead of the geometry center', () => {
    const particles = createTestParticles();
    const center = Vec3.create(1, 2, 3);
    for (const indices of [OrderedSet.ofBounds(0, 3), SortedArray.ofSortedArray([0, 1, 2])]) {
      const data = createTargetParticleTransform(
        particles,
        indices,
        sphereOffCenter,
        100,
        1000,
        false,
        undefined,
        center,
      );
      const t = instanceOrder(data);
      for (let i = 0; i < 3; ++i) {
        expect(t[i * 16 + 12]).toBe(particles.coordinates[i * 3 + 0] - 1);
        expect(t[i * 16 + 13]).toBe(particles.coordinates[i * 3 + 1] - 2);
        expect(t[i * 16 + 14]).toBe(particles.coordinates[i * 3 + 2] - 3);
      }
    }
  });

  it('gathers non-contiguous indices', () => {
    const particles = createTestParticles();
    const data = createTargetParticleTransform(
      particles,
      OrderedSet.ofSortedArray([0, 2]),
      sphereOffCenter,
      100,
      1000,
      false,
    );
    const t = instanceOrder(data);

    expect(data.instanceCount.ref.value).toBe(2);
    expect(t[12]).toBe(1 - 10);
    expect(t[16 + 12]).toBe(7 - 10);
  });

  it('scales by the particle radius', () => {
    const particles = createTestParticles();
    const data = createTargetParticleTransform(particles, OrderedSet.ofBounds(0, 3), sphereOffCenter, 100, 1000, true);
    const t = instanceOrder(data);

    for (let i = 0; i < 3; ++i) {
      const s = particles.radii![i];
      expect(t[i * 16 + 0]).toBe(s);
      expect(t[i * 16 + 5]).toBe(s);
      expect(t[i * 16 + 10]).toBe(s);
      // translation accounts for the scaled basis
      expect(t[i * 16 + 12]).toBe(particles.coordinates[i * 3 + 0] - s * 10);
      expect(t[i * 16 + 13]).toBe(particles.coordinates[i * 3 + 1] - s * 20);
      expect(t[i * 16 + 14]).toBe(particles.coordinates[i * 3 + 2] - s * 30);
    }
  });

  it('matches between the bulk and gather paths', () => {
    const particles = createTestParticles();
    const bulk = createTargetParticleTransform(particles, OrderedSet.ofBounds(0, 3), sphereOffCenter, 100, 1000, false);
    // a raw SortedArray is not normalized to an Interval, forcing the per-instance gather path
    const gather = createTargetParticleTransform(
      particles,
      SortedArray.ofSortedArray([0, 1, 2]),
      sphereOffCenter,
      100,
      1000,
      false,
    );

    expect(Array.from(instanceOrder(gather))).toEqual(Array.from(instanceOrder(bulk)));
  });

  it('keeps the transforms once, in the grid order, through updates, moves and a matrix', () => {
    // particles spread over several grid cells: the grid order not the particles'
    const n = 40;
    const particles: ParticleList = {
      ...createTestParticles(),
      count: n,
      keys: Int32Array.from({ length: n }, (_, i) => i),
      targets: new Int32Array(n),
      coordinates: Float32Array.from({ length: n * 3 }, (_, i) => ((i * 7919) % 97) * 3 - 150),
      radii: new Float32Array(n).fill(1),
    };
    const expected = (center: Vec3) => {
      const out = new Float32Array(n * 16);
      for (let i = 0; i < n; ++i) {
        Mat4.toArray(Mat4.identity(), out, i * 16);
        for (let k = 0; k < 3; ++k) out[i * 16 + 12 + k] = particles.coordinates[i * 3 + k] - center[k];
      }
      return Array.from(out);
    };
    const data = createTargetParticleTransform(particles, OrderedSet.ofBounds(0, n), sphereOffCenter, 20, 4, false);
    // one copy: the grid's, which is also what is drawn
    expect(data.transform.ref.value).toBe(data.aTransform.ref.value);
    expect(data.transform.ref.value).toBe(data.instanceGrid.ref.value.cellTransform);
    expect(Array.from(data.aInstance.ref.value)).not.toEqual(Array.from({ length: n }, (_, i) => i));
    expect(Array.from(instanceOrder(data))).toEqual(expected(sphereOffCenter.center));

    // updated: new transforms, not written into the grid's (still read by what was built from it)
    const grid = data.instanceGrid.ref.value;
    const before = Array.from(grid.cellTransform);
    createTargetParticleTransform(particles, OrderedSet.ofBounds(0, n), sphereAtOrigin, 20, 4, false, data);
    expect(Array.from(grid.cellTransform)).toEqual(before);
    expect(data.transform.ref.value).toBe(data.aTransform.ref.value);
    expect(Array.from(instanceOrder(data))).toEqual(expected(sphereAtOrigin.center));

    // moved: the grid's moved, the same one copy
    expect(moveTransformData(data, Mat4.fromTranslation(Mat4(), Vec3.create(5, 0, 0)))).toBe(true);
    expect(data.transform.ref.value).toBe(data.aTransform.ref.value);
    const moved = expected(Vec3.create(-5, 0, 0));
    expect(Array.from(instanceOrder(data))).toEqual(moved);

    // a matrix: the instances' order restored for the rebuild, the transforms as before under it; one copy again
    // once the matrix is gone
    Mat4.fromTranslation(data.matrix.ref.value, Vec3.create(0, 7, 0));
    updateTransformData(data, sphereAtOrigin, 20, 4);
    expect(data.transform.ref.value).not.toBe(data.aTransform.ref.value);
    expect(Array.from(data.transform.ref.value.subarray(0, n * 16))).toEqual(moved);
    const drawn = data.aTransform.ref.value;
    for (let i = 0; i < n; ++i) {
      const id = data.aInstance.ref.value[i];
      expect(drawn[i * 16 + 13]).toBe(moved[id * 16 + 13] + 7);
    }
    Mat4.setIdentity(data.matrix.ref.value);
    updateTransformData(data, sphereAtOrigin, 20, 4, true);
    expect(data.transform.ref.value).toBe(data.aTransform.ref.value);
    expect(Array.from(instanceOrder(data))).toEqual(moved);
  });

  it('rotates, scales and centers as the list transforms, without keeping a copy of them', () => {
    const rotated = (): ParticleList => {
      const q = Quat.setAxisAngle(Quat(), Vec3.normalize(Vec3(), Vec3.create(1, 2, 3)), 0.7);
      return {
        ...createTestParticles(),
        rotations: new Float32Array([0, 0, 0, 1, ...q, ...Quat.conjugate(Quat(), q)]),
      };
    };
    for (const scaleByRadius of [false, true]) {
      for (const indices of [OrderedSet.ofBounds(0, 3), SortedArray.ofSortedArray([0, 2])]) {
        const particles = rotated();
        const center = Vec3.create(10, 20, 30);
        const data = createTargetParticleTransform(particles, indices, sphereOffCenter, 100, 1000, scaleByRadius);
        // the transforms a target used before: the list's, scaled, then the center subtracted
        const t = instanceOrder(data);
        const reference = getParticleTransforms(rotated());
        for (let i = 0; i < OrderedSet.size(indices); ++i) {
          const p = OrderedSet.getAt(indices, i);
          const s = scaleByRadius ? particles.radii![p] : 1;
          const m = Mat4.fromArray(Mat4(), reference, p * 16);
          for (let j = 0; j < 12; ++j) m[j] *= s;
          for (let j = 0; j < 12; ++j) expect(t[i * 16 + j]).toBeCloseTo(m[j], 5);
          for (let k = 0; k < 3; ++k) {
            const moved = m[k] * center[0] + m[4 + k] * center[1] + m[8 + k] * center[2];
            expect(t[i * 16 + 12 + k]).toBeCloseTo(m[12 + k] - moved, 4);
          }
          expect(t[i * 16 + 15]).toBe(1);
        }
        expect(particles._propertyData['particle-transforms']).toBeUndefined();
      }
    }
  });

  it("draws a coarse sample's particles larger by its scale or its runs' (as the page store), matrices and poses alike", () => {
    // three particles, radii 2, 3, 4 (`createTestParticles`); a list's scale for all, or by runs ([0, 2) 1.5, [2, 3) 4)
    const offsets = Int32Array.from([0, 2, 3]);
    const cases: { list: Partial<ParticleList>; scale: (p: number) => number }[] = [
      { list: { scale: 2 }, scale: () => 2 },
      {
        list: { scales: ParticleValues.ofRuns(offsets, Float32Array.from([1.5, 4])) },
        scale: (p) => (p < 2 ? 1.5 : 4),
      },
      // by particle (a tile view's, concatenated)
      { list: { scales: Float32Array.of(1.5, 1.5, 4) }, scale: (p) => (p < 2 ? 1.5 : 4) },
    ];
    const at = Vec3.create(0, 0, 0);
    for (const { list, scale } of cases) {
      for (const scaleByRadius of [false, true]) {
        for (const indices of [OrderedSet.ofBounds(0, 3), SortedArray.ofSortedArray([0, 2])]) {
          const plain = createTestParticles();
          const particles: ParticleList = { ...createTestParticles(), ...list };
          const by = (p: number) => scale(p) * (scaleByRadius ? plain.radii![p] : 1);
          // matrices: each instance's basis its unscaled one times its scale
          const base = instanceOrder(createTargetParticleTransform(plain, indices, sphereOffCenter, 100, 1000, false));
          const t = instanceOrder(
            createTargetParticleTransform(particles, indices, sphereOffCenter, 100, 1000, scaleByRadius),
          );
          for (let i = 0; i < OrderedSet.size(indices); ++i) {
            const p = OrderedSet.getAt(indices, i);
            for (let j = 0; j < 12; ++j) expect(t[i * 16 + j]).toBeCloseTo(base[i * 16 + j] * by(p), 5);
          }
          // poses: an instance's invariant center placed by its scale, the grid's sphere grown by the largest
          const data = createTargetParticleTransform(
            particles,
            indices,
            sphereOffCenter,
            100,
            1000,
            scaleByRadius,
            undefined,
            at,
            false,
            true,
          );
          const poses = getObjectTransforms(data);
          expect(poses.kind).toBe('poses');
          const point = Vec3();
          let max = 1;
          for (let i = 0; i < OrderedSet.size(indices); ++i) {
            const p = OrderedSet.getAt(indices, i);
            InstanceTransforms.getPoint(poses, i, sphereOffCenter.center, point);
            const position = Vec3.fromArray(Vec3(), plain.coordinates, p * 3);
            // the invariant center's offset from the placed point (the origin) scaled, rotated (no rotations: as is)
            expect(Vec3.distance(point, position)).toBeCloseTo(Vec3.magnitude(sphereOffCenter.center) * by(p), 4);
            max = Math.max(max, by(p));
          }
          expect(InstanceTransforms.getMaxScaleOfAll(poses)).toBeCloseTo(max, 5);
          // another target's particles of the list: by particle, its poses' scales the same array (one a list)
          const other = getObjectTransforms(
            createTargetParticleTransform(
              particles,
              SortedArray.ofSortedArray([1]),
              sphereOffCenter,
              100,
              1000,
              scaleByRadius,
              undefined,
              at,
              false,
              true,
            ),
          );
          if (poses.kind === 'poses' && poses.scales && other.kind === 'poses' && other.scales) {
            expect(other.scales).toBe(poses.scales);
          }
        }
      }
    }
  });

  it('a texture mesh by poses: its bounds and positions those by matrices', () => {
    const particles = createTestParticles();
    const q = Quat.setAxisAngle(Quat(), Vec3.create(0, 0, 1), Math.PI / 3);
    particles.rotations = new Float32Array([0, 0, 0, 1, ...q, 0, 0, 0, 1]);
    const mesh = TextureMesh.createEmpty();
    Sphere3D.copy(mesh.boundingSphere, sphereOffCenter);
    mesh.vertexCount = 1;
    mesh.meta.vertexData = {
      vertices: new Float32Array([10, 21, 30, 1]),
      normals: new Float32Array([1, 0, 0, 0]),
    } as never;
    const [byMatrices, byPoses] = [false, true].map((poses) => {
      const transform = createTargetParticleTransform(
        particles,
        OrderedSet.ofBounds(0, 3),
        sphereOffCenter,
        100,
        1000,
        true,
        undefined,
        Vec3(),
        poses,
        poses && isPosesGeometry('texture-mesh'),
      );
      expect(getObjectTransforms(transform).kind).toBe(poses ? 'poses' : 'matrices');
      const values = TextureMesh.Utils.createValuesSimple(mesh, {}, 0 as never, 1, transform);
      const it = TextureMesh.Utils.createPositionIterator(mesh, transform);
      const points: number[][] = [];
      while (it.hasNext) {
        const { position, normal } = it.move().location as { position: Vec3; normal: Vec3 };
        points.push([...position, ...normal]);
      }
      return { sphere: values.boundingSphere.ref.value, points };
    });
    expect(byPoses.points.length).toBe(3);
    for (let i = 0; i < 3; ++i) {
      for (let k = 0; k < 6; ++k) expect(byPoses.points[i][k]).toBeCloseTo(byMatrices.points[i][k], 3);
    }
    expect(Vec3.distance(byPoses.sphere.center, byMatrices.sphere.center)).toBeLessThan(1e-3);
    expect(byPoses.sphere.radius).toBeCloseTo(byMatrices.sphere.radius, 3);
  });

  it('sticks by poses: their bounds and positions those by matrices', () => {
    const particles = createTestParticles();
    const q = Quat.setAxisAngle(Quat(), Vec3.create(0, 0, 1), Math.PI / 3);
    particles.rotations = new Float32Array([0, 0, 0, 1, ...q, 0, 0, 0, 1]);
    const builder = CylindersBuilder.create();
    builder.add(1, 2, 3, 7, 5, 4, 1, true, true, 2, 0);
    const sticks = builder.getCylinders();
    const [byMatrices, byPoses] = [false, true].map((poses) => {
      const at = Vec3.create(2, 0, 1);
      const byKind = poses && isPosesGeometry('cylinders');
      const indices = OrderedSet.ofBounds(0, 3);
      const transform = createTargetParticleTransform(
        ...([particles, indices, sticks.boundingSphere, 100, 1000, true, undefined, at, poses, byKind] as const),
      );
      expect(getObjectTransforms(transform).kind).toBe(poses ? 'poses' : 'matrices');
      const values = Cylinders.Utils.createValuesSimple(sticks, {}, 0 as never, 1, transform);
      Cylinders.Utils.updateBoundingSphere(values, sticks);
      const it = Cylinders.Utils.createPositionIterator(sticks, transform);
      const points: number[][] = [];
      while (it.hasNext) points.push([...(it.move().location as { position: Vec3 }).position]);
      return { sphere: values.boundingSphere.ref.value, points };
    });
    expect(byPoses.points.length).toBe(6);
    byPoses.points.forEach((p, i) => p.forEach((x, k) => expect(x).toBeCloseTo(byMatrices.points[i][k], 3)));
    expect(Vec3.distance(byPoses.sphere.center, byMatrices.sphere.center)).toBeLessThan(1e-3);
    expect(byPoses.sphere.radius).toBeCloseTo(byMatrices.sphere.radius, 3);
  });

  it("sizes a pack's target's cells by its particles' bounds, no pass over them", () => {
    // two targets as runs (a pack's), a radius each; positions spread, rotated
    const count = 40;
    const coordinates = new Float32Array(count * 3);
    const rotations = new Float32Array(count * 4);
    for (let i = 0; i < count; ++i) {
      coordinates.set([Math.sin(i) * 300, Math.cos(i * 1.3) * 200, (i % 7) * 40], i * 3);
      const q = Quat.setAxisAngle(Quat(), Vec3.normalize(Vec3(), Vec3.create(1, i, 2)), i * 0.4);
      rotations.set(q, i * 4);
    }
    const offsets = Int32Array.from([0, 25, count]);
    const list = (runs: boolean): ParticleList => ({
      ...createTestParticles(),
      count,
      coordinates,
      rotations,
      targets: runs
        ? ParticleValues.ofRuns(offsets, Int32Array.from([0, 1]))
        : new Int32Array(count).fill(0, 0, 25).fill(1, 25),
      targetInfo: new Map([
        [0, {}],
        [1, {}],
      ]),
      radii: ParticleValues.ofRuns(offsets, Float32Array.from([2, 3])),
      customProperties: new CustomProperties(),
      _propertyData: Object.create(null),
    });
    const indices = OrderedSet.ofBounds(0, 25);
    const invariant = Sphere3D.create(Vec3.create(1, -2, 0.5), 4);
    const writes = vi.spyOn(InstanceTransforms, 'writePoints');
    for (const center of [Vec3.create(1, -2, 0.5), Vec3.create(4, 0, -3)]) {
      const particles = list(true);
      writes.mockClear();
      // poses (spheres' geometry), culled on the GPU (the cell size by the box), scaled by the radius: no pass, the grid
      // pending (built where a CPU cull needs it), a few instances' sphere by the boundary helper (a point at a time)
      const data = createTargetParticleTransform(
        particles,
        indices,
        invariant,
        100,
        1000,
        true,
        undefined,
        center,
        true,
        true,
      );
      const sphere = calculateTransformDataBoundingSphere(invariant, data);
      expect(writes).not.toHaveBeenCalled();
      expect(data.instanceGrid.ref.value.pending).toBeDefined();
      // every instance's center within the sphere less the invariant radius
      const t = getObjectTransforms(data);
      expect(t.kind).toBe('poses');
      const point = Vec3();
      for (let i = 0; i < 25; ++i) {
        InstanceTransforms.getPoint(t, i, invariant.center, point);
        expect(Vec3.distance(point, sphere.center)).toBeLessThanOrEqual(sphere.radius - invariant.radius + 1e-3);
      }
      // the placed point the invariant center: the cell size as from the instances' box
      if (Vec3.exactEquals(center, invariant.center)) {
        writes.mockClear();
        const computed = createTargetParticleTransform(
          list(false),
          indices,
          invariant,
          100,
          1000,
          true,
          undefined,
          center,
          true,
          true,
        );
        // without runs no bounds: the box's pass
        expect(writes).toHaveBeenCalledTimes(1);
        expect(data.instanceGrid.ref.value.cellSize).toBe(computed.instanceGrid.ref.value.cellSize);
      }
    }
    writes.mockRestore();
  });

  it("keeps a GPU-culled target's pending grid and cell size where its particles are posed otherwise", () => {
    const count = 40;
    const coordinates = new Float32Array(count * 3).map((_, k) => (k % 3 === 0 ? (k / 3) * 30 : (k % 3) * 5));
    const offsets = Int32Array.from([0, count]);
    const list: ParticleList = {
      ...createTestParticles(),
      count,
      coordinates,
      targets: ParticleValues.ofRuns(offsets, Int32Array.from([0])),
      radii: undefined,
      customProperties: new CustomProperties(),
      _propertyData: Object.create(null),
    };
    const indices = OrderedSet.ofBounds(0, count);
    const invariant = Sphere3D.create(Vec3(), 2);
    const create = (particles: ParticleList, data?: TransformData, posed = false) =>
      createTargetParticleTransform(particles, indices, invariant, 100, 1000, false, data, Vec3(), true, true, posed);
    const data = create(list);
    const grid = data.instanceGrid.ref.value;
    const cellSize = data.instanceCellSize.ref.value;
    expect(grid.pending).toBeDefined();
    // posed otherwise, spread wider (another cell size by the bounds): the grid and its size kept
    const spread = new Float32Array(coordinates).map((v, k) => (k % 3 === 0 ? v * 3 : v));
    create(Particle.withPoses(list, spread), data, true);
    expect(data.instanceGrid.ref.value).toBe(grid);
    expect(data.instanceCellSize.ref.value).toBe(cellSize);
    // not posed (other particles): sized by their bounds again
    create(
      { ...list, coordinates: spread, customProperties: new CustomProperties(), _propertyData: Object.create(null) },
      data,
    );
    expect(data.instanceCellSize.ref.value).not.toBe(cellSize);
    expect(data.instanceGrid.ref.value.pending).toBeDefined();
    // the arrays the same, perhaps written in place: what is held of them is another list's (`pose-sets.ts`)
    const sourceOf = (particles: ParticleList) => (getObjectTransforms(create(particles)) as InstancePoses).source;
    expect(sourceOf(list)).toBeDefined();
    expect(sourceOf(Particle.withPoses(list, coordinates))).not.toBe(sourceOf(list));
    expect(sourceOf(Particle.withTargets(list, new Map()))).toBe(sourceOf(list));
  });
});

describe('targetGeometryPropsChanged', () => {
  // a structure target's props hold every type's params side by side: another type of the same values is another
  // geometry (a surface kept on a type's change drew the one before)
  it('is changed by a change of type alone', () => {
    const target: ParticleTarget = {
      kind: 'sites',
      sites: { count: 1, positions: new Float32Array([0, 0, 0]), radii: new Float32Array([1]) },
    };
    const props = PD.getDefaultValues(ParticleTargetStructureParams);
    const types = ['gaussian-surface', 'blob-surface', 'molecular-surface', 'spacefill'];
    for (const from of types) {
      for (const to of types) {
        const a = { ...props, type: from } as unknown as ParticleTargetProps;
        const b = { ...props, type: to } as unknown as ParticleTargetProps;
        expect(targetGeometryPropsChanged(target, a, b, undefined), `${from} → ${to}`).toBe(from !== to);
      }
    }
  });
});
