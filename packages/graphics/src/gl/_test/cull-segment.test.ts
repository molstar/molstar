/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { InstanceTransforms } from '@molstar/core/math/geometry/instance-transforms';
import { calcInstanceGrid, type InstanceGrid } from '@molstar/core/math/geometry/instance-grid';
import { Frustum3D } from '@molstar/core/math/geometry/primitives/frustum3d';
import { Plane3D } from '@molstar/core/math/geometry/primitives/plane3d';
import { Sphere3D } from '@molstar/core/math/geometry/primitives/sphere3d';
import { Mat4 } from '@molstar/core/math/linear-algebra/3d/mat4';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { Vec4 } from '@molstar/core/math/linear-algebra/3d/vec4';
import { ValueCell } from '@molstar/core/util/value-cell';
import { Clip } from '@molstar/core/util/clip';
import {
  type CullValues,
  createInstancePositions,
  createSegmentedMdbList,
  getLevelSpread,
  getLevelSpreadLeast,
  getLevelSpreadMost,
  LevelSpread,
  type LodLevelsValue,
  LodView,
  setInstanceSpreads,
  ZeroCullSegment,
} from '../renderable.js';
import { createGraphicsStats } from '../stats.js';

/** a view of a context with integers in shaders (the renderer's `spread`): the levels by stride spread */
const SpreadView = (spread = LevelSpread) => ({ ...LodView(), spread });

/** 20^3 instances 10 Å apart, of spheres of radius 2, in cells of 20 Å, batches of 64 Å (up to 27 cells) */
function createGrid(): InstanceGrid {
  const n = 20;
  const count = n * n * n;
  const transform = new Float32Array(count * 16);
  const instance = new Float32Array(count);
  for (let i = 0; i < count; ++i) {
    const m = Mat4.fromTranslation(
      Mat4(),
      Vec3.create((i % n) * 10, (Math.floor(i / n) % n) * 10, Math.floor(i / (n * n)) * 10),
    );
    Mat4.toArray(m, transform, i * 16);
    instance[i] = i;
  }
  return calcInstanceGrid(
    { instanceCount: count, instance, transform, invariantBoundingSphere: Sphere3D.create(Vec3(), 2) },
    20,
    64,
  );
}

/** the instances' factors on their distances, in the grid's order */
function gridSpreads(grid: InstanceGrid) {
  return Float32Array.from({ length: grid.cellOffsets[grid.cellCount] }, (_, k) =>
    getLevelSpread(grid.cellTransform[k * 16 + 12], grid.cellTransform[k * 16 + 13], grid.cellTransform[k * 16 + 14]),
  );
}

function view(eye: Vec3, target: Vec3) {
  const t = Math.tan(Math.PI / 8);
  const projection = Mat4.perspective(Mat4(), -t, t, t, -t, 1, 2000);
  const viewMatrix = Mat4.lookAt(Mat4(), eye, target, Vec3.create(0, 1, 0));
  const frustum = Frustum3D();
  Frustum3D.fromProjectionMatrix(frustum, Mat4.mul(Mat4(), projection, viewMatrix));
  const cameraPlane = Plane3D();
  Plane3D.copy(cameraPlane, frustum[Frustum3D.PlaneIndex.Near]);
  cameraPlane.constant -= Plane3D.distanceToPoint(cameraPlane, eye);
  return { frustum, cameraPlane };
}

/**
 * The draws per level as the cells give them one by one (contiguous ranges joined); without the cells of class `drop`
 * against `clip`: those it clips whole, or for the ghost pass those it does not reach
 */
function referenceDraws(
  grid: InstanceGrid,
  levels: LodLevelsValue,
  frustum: Frustum3D,
  cameraPlane: Plane3D,
  clip?: Clip.Objects,
  drop: Clip.SphereClass = Clip.SphereClass.All,
  spread = LevelSpread,
) {
  const draws: number[][] = levels.map(() => []);
  const s = Sphere3D();
  for (let c = 0; c < grid.cellCount; ++c) {
    const begin = grid.cellOffsets[c];
    const count = grid.cellOffsets[c + 1] - begin;
    if (count === 0) continue;
    Sphere3D.fromArray(s, grid.cellSpheres, c * 4);
    if (!Frustum3D.intersectsSphere3D(frustum, s)) continue;
    if (clip && Clip.classifySphere(clip, s) === drop) continue;
    const d = Plane3D.distanceToPoint(cameraPlane, s.center);
    for (let j = 0; j < levels.length; ++j) {
      // over the instances' spread (`LodView.spread`): a cell at every level its instances may be at
      const [min, max] = [levels[j][0] / getLevelSpreadMost(spread), levels[j][1] / getLevelSpreadLeast(spread)];
      if (d + s.radius < min || d - s.radius > max) continue;
      const list = draws[j];
      const last = list.length - 2;
      if (last >= 0 && list[last] + list[last + 1] === begin) list[last + 1] += count;
      else list.push(begin, count);
    }
  }
  return draws;
}

describe('culling a segment', () => {
  const grid = createGrid();
  const values: CullValues = {
    drawCount: ValueCell.create(6000),
    instanceCount: ValueCell.create(grid.cellOffsets[grid.cellCount]),
    uLod: ValueCell.create(Vec4()),
    instanceGrid: ValueCell.create(grid),
    instanceCellSize: ValueCell.create(grid.cellSize),
    boundingSphere: ValueCell.create(Sphere3D.create(Vec3.create(95, 95, 95), 170)),
  };

  it.each([
    ['whole, one level', [0, 0, -400], [[0, 1e7, 600, 1]]],
    [
      'whole, levels',
      [95, 95, -300],
      [
        [0, 380, 600, 1],
        [380, 450, 60, 2],
        [450, 1e7, 6, 4],
      ],
    ],
    [
      'inside, levels',
      [95, 95, 40],
      [
        [0, 60, 600, 1],
        [60, 120, 60, 2],
        [120, 1e7, 6, 4],
      ],
    ],
    [
      'partly outside the view',
      [300, 95, -100],
      [
        [0, 250, 600, 1],
        [250, 1e7, 60, 2],
      ],
    ],
  ] as const)('draws what the cells give one by one: %s', (_, eye, levels) => {
    const { frustum, cameraPlane } = view(Vec3.create(eye[0], eye[1], eye[2]), Vec3.create(95, 95, 95));
    const value = levels.map((l) => [...l]) as unknown as LodLevelsValue;
    const lodLevels = ValueCell.create(value);
    const mdb = createSegmentedMdbList();
    const prepared = mdb.prepare(lodLevels, grid.cellCount, false, SpreadView());
    mdb.cullSegment(
      { ...values, lodLevels },
      ZeroCullSegment,
      prepared,
      cameraPlane,
      frustum,
      null,
      createGraphicsStats(),
      false,
    );
    const draws = mdb.list.map((l) => {
      const out: number[] = [];
      for (let i = 0; i < l.count; ++i) out.push(l.baseInstances[i], l.instanceCounts[i]);
      return out;
    });
    const reference = referenceDraws(grid, value, frustum, cameraPlane);
    expect(draws).toEqual(reference);
    // something drawn, and in the views with levels at more than one level
    expect(reference.flat().length).toBeGreaterThan(0);
  });

  it("draws by the view's spread, none to the most", () => {
    const { frustum, cameraPlane } = view(Vec3.create(95, 95, -300), Vec3.create(95, 95, 95));
    const value = [
      [0, 600, 600, 1],
      [600, 1e7, 60, 2],
    ] as unknown as LodLevelsValue;
    const lodLevels = ValueCell.create(value);
    const drawn = [0, LevelSpread, 1].map((spread) => {
      const mdb = createSegmentedMdbList();
      const prepared = mdb.prepare(lodLevels, grid.cellCount, false, SpreadView(spread));
      const stats = createGraphicsStats();
      mdb.cullSegment({ ...values, lodLevels }, ZeroCullSegment, prepared, cameraPlane, frustum, null, stats, false);
      const draws = mdb.list.map((l) => {
        const out: number[] = [];
        for (let i = 0; i < l.count; ++i) out.push(l.baseInstances[i], l.instanceCounts[i]);
        return out;
      });
      expect(draws, `${spread}`).toEqual(
        referenceDraws(grid, value, frustum, cameraPlane, undefined, undefined, spread),
      );
      return mdb.list.reduce(
        (n, l) => n + Array.from(l.instanceCounts.slice(0, l.count)).reduce((a, b) => a + b, 0),
        0,
      );
    });
    // the wider the spread, the more cells at both levels
    expect(drawn[1]).toBeGreaterThan(drawn[0]);
    expect(drawn[2]).toBeGreaterThan(drawn[1]);
  });

  it("draws an instance at the levels of its own spread distance, given the instances' factors", () => {
    const eye = Vec3.create(95, 95, -300);
    const { frustum, cameraPlane } = view(eye, Vec3.create(95, 95, 95));
    const value = [
      [0, 380, 600, 1],
      [380, 450, 60, 2],
      [450, 1e7, 6, 4],
    ] as unknown as LodLevelsValue;
    const lodLevels = ValueCell.create(value);
    // the instances' spheres and factors in their drawn order (the grid's)
    const count = grid.cellOffsets[grid.cellCount];
    const spheres = new Float32Array(count * 4);
    const spreads = new Float32Array(count);
    for (let k = 0; k < count; ++k) {
      const [x, y, z] = [
        grid.cellTransform[k * 16 + 12],
        grid.cellTransform[k * 16 + 13],
        grid.cellTransform[k * 16 + 14],
      ];
      spheres.set([x, y, z, 2], k * 4);
      spreads[k] = getLevelSpread(x, y, z);
    }
    /** the instances drawn by level */
    const cull = (withSpreads: boolean) => {
      const mdb = createSegmentedMdbList();
      mdb.cullSegment(
        { ...values, lodLevels },
        ZeroCullSegment,
        mdb.prepare(lodLevels, grid.cellCount, false, SpreadView()),
        cameraPlane,
        frustum,
        null,
        createGraphicsStats(),
        false,
        false,
        () => spheres,
        withSpreads ? () => spreads : undefined,
      );
      return mdb.list.map((l) => {
        const drawn = new Set<number>();
        for (let i = 0; i < l.count; ++i)
          for (let k = 0; k < l.instanceCounts[i]; ++k) drawn.add(l.baseInstances[i] + k);
        return drawn;
      });
    };
    const exact = cull(true);
    const s = Sphere3D();
    let reached = 0;
    // an instance's cell (its range of the draw order)
    const cellOf = new Int32Array(count);
    for (let c = 0; c < grid.cellCount; ++c) cellOf.fill(c, grid.cellOffsets[c], grid.cellOffsets[c + 1]);
    const wholeAt = (j: number, c: number) => {
      for (let i = grid.cellOffsets[c]; i < grid.cellOffsets[c + 1]; ++i) if (!exact[j].has(i)) return false;
      return true;
    };
    for (let k = 0; k < count; ++k) {
      Sphere3D.fromArray(s, spheres, k * 4);
      const d = Plane3D.distanceToPoint(cameraPlane, s.center);
      const inView = Frustum3D.intersectsSphere3D(frustum, s);
      for (let j = 0; j < value.length; ++j) {
        // the levels its spheres' distances times its factor reach (the vertex stage's); within a hair of a range's
        // end either way (the numbers' difference)
        const nearest = (d - 2) * spreads[k];
        const farthest = (d + 2) * spreads[k];
        const within = farthest >= value[j][0] + 1e-3 && nearest <= value[j][1] - 1e-3;
        const outside = farthest < value[j][0] - 1e-3 || nearest > value[j][1] + 1e-3;
        if (inView && within) expect(exact[j].has(k)).toBe(true);
        // else only by its cell drawn whole there, the vertex stage deciding (its one by one too fragmented)
        if (outside && exact[j].has(k)) expect(wholeAt(j, cellOf[k])).toBe(true);
        if (exact[j].has(k) && j > 0) reached++;
      }
    }
    expect(reached).toBeGreaterThan(0);
    // fewer draws than by the levels' spread alone (every level a cell's instances may be at)
    const widened = cull(false);
    const total = (ls: Set<number>[]) => ls.reduce((n, l) => n + l.size, 0);
    expect(total(exact)).toBeLessThan(total(widened));
  });

  it('draws a deep view of spread levels in few entries, a cell whole where its instances one by one fragment', () => {
    // looking along the grid from within, a boundary every 40 Å: most cells across one under the spread
    const eye = Vec3.create(95, 95, -10);
    const { frustum, cameraPlane } = view(eye, Vec3.create(95, 95, 95));
    const lodLevels = ValueCell.create([
      [0, 40, 600, 1],
      [40, 80, 300, 2],
      [80, 120, 150, 4],
      [120, 160, 75, 8],
      [160, 1e7, 30, 16],
    ] as unknown as LodLevelsValue);
    const count = grid.cellOffsets[grid.cellCount];
    const spheres = new Float32Array(count * 4);
    const spreads = new Float32Array(count);
    for (let k = 0; k < count; ++k) {
      const [x, y, z] = [12, 13, 14].map((o) => grid.cellTransform[k * 16 + o]);
      spheres.set([x, y, z, 2], k * 4);
      spreads[k] = getLevelSpread(x, y, z);
    }
    /** the draw entries over the levels */
    const entries = (withSpreads: boolean) => {
      const mdb = createSegmentedMdbList();
      mdb.cullSegment(
        { ...values, lodLevels },
        ZeroCullSegment,
        mdb.prepare(lodLevels, grid.cellCount, false, SpreadView()),
        cameraPlane,
        frustum,
        null,
        createGraphicsStats(),
        false,
        false,
        () => spheres,
        withSpreads ? () => spreads : undefined,
      );
      return mdb.list.reduce((n, l) => n + l.count, 0);
    };
    const whole = entries(false);
    expect(whole).toBeGreaterThan(0);
    // a cell by its instances no more entries than whole (runs joined across cells lost), not an entry about every
    // instance (1065 one by one, 270 the cells whole, 520 so)
    expect(entries(true)).toBeLessThanOrEqual(2 * whole);
  });

  it("draws the instances a cap's plane cuts in view, each at the one level of its nearest point", () => {
    // askew: the plane through instances at differing distances
    const eye = Vec3.create(60, 80, -40);
    const { frustum, cameraPlane } = view(eye, Vec3.create(95, 95, 95));
    // the instances' spheres in their drawn order (the grid's)
    const count = grid.cellOffsets[grid.cellCount];
    const spheres = new Float32Array(count * 4);
    for (let k = 0; k < count; ++k) {
      spheres.set(
        [grid.cellTransform[k * 16 + 12], grid.cellTransform[k * 16 + 13], grid.cellTransform[k * 16 + 14], 2],
        k * 4,
      );
    }
    const spreads = gridSpreads(grid);
    // a plane through the instances, a boundary of the levels within the reach of those it cuts (by their factors too)
    const distance = Plane3D.distanceToPoint(cameraPlane, Vec3.create(90, 90, 50));
    const boundary = distance - 1.37;
    const value = Object.assign(
      [
        [0, boundary, 600, 1, 1, 0],
        [boundary, 1e7, 60, 1, 1, 600],
      ],
      { ranges: true },
    ) as unknown as LodLevelsValue;
    const lodLevels = ValueCell.create(value);
    const mdb = createSegmentedMdbList();
    const cut = { plane: cameraPlane, frustum, distance, clipObjects: undefined, clipIndex: -1, frame: {} as never };
    mdb.cutSegment(
      { ...values, lodLevels },
      ZeroCullSegment,
      mdb.prepare(lodLevels, 1, true, SpreadView()),
      spheres,
      cut,
      true,
      undefined,
      () => spreads,
    );
    const drawn = mdb.list.map((l) => {
      const out: number[] = [];
      for (let i = 0; i < l.count; ++i) {
        for (let k = 0; k < l.instanceCounts[i]; ++k) out.push(l.baseInstances[i] + k);
      }
      return out.sort((a, b) => a - b);
    });
    // every instance looked at (not by the grid's cells): its sphere at the plane and in the frustum
    const reference: number[][] = [[], []];
    const s = Sphere3D();
    for (let k = 0; k < count; ++k) {
      Sphere3D.fromArray(s, spheres, k * 4);
      const d = Plane3D.distanceToPoint(cameraPlane, s.center);
      if (d - 2 >= distance || d + 2 < distance || !Frustum3D.intersectsSphere3D(frustum, s)) continue;
      reference[(d - 2) * spreads[k] < boundary ? 0 : 1].push(k);
    }
    // its nearest point's distance times its factor
    const nearest = (k: number) =>
      (Plane3D.distanceToPoint(cameraPlane, Sphere3D.fromArray(s, spheres, k * 4).center) - 2) * spreads[k];
    for (let j = 0; j < 2; ++j) {
      // at its level, and at the other one only within the margin of the boundary (the vertex stage's numbers differ)
      const extra = drawn[j].filter((k) => !reference[j].includes(k));
      expect(drawn[j].filter((k) => reference[j].includes(k))).toEqual(reference[j]);
      for (const k of extra) expect(Math.abs(nearest(k) - boundary)).toBeLessThan(0.2);
      expect(reference[j].length).toBeGreaterThan(0);
    }
    // not at every level its sphere reaches: most reach both
    const both = reference.flat().filter((k) => nearest(k) < boundary && nearest(k) + 4 > boundary);
    expect(drawn[0].length + drawn[1].length).toBeLessThan(reference.flat().length + both.length / 2);
  });

  it('draws the instances a clip object cuts, found by the cells as one by one', () => {
    const { frustum, cameraPlane } = view(Vec3.create(60, 80, -40), Vec3.create(95, 95, 95));
    const count = grid.cellOffsets[grid.cellCount];
    const spheres = new Float32Array(count * 4);
    for (let k = 0; k < count; ++k) {
      spheres.set(
        [grid.cellTransform[k * 16 + 12], grid.cellTransform[k * 16 + 13], grid.cellTransform[k * 16 + 14], 2],
        k * 4,
      );
    }
    const object = (type: 'plane' | 'sphere', scale: number) => ({
      type,
      invert: false,
      position: Vec3.create(95, 95, 95),
      rotation: { axis: Vec3.create(1, 0, 0), angle: 20 },
      scale: Vec3.create(scale, scale, scale),
      transform: Mat4.identity(),
    });
    const clipObjects = Clip.getClip({
      variant: 'pixel',
      objects: [object('plane', 1), object('sphere', 90)],
    } as Clip.Props).objects;
    for (const clipIndex of [0, 1]) {
      for (const inView of [true, false]) {
        const cut = { plane: cameraPlane, frustum, distance: -1, clipObjects, clipIndex, frame: {} as never };
        const draw = (batchCount: number) => {
          const mdb = createSegmentedMdbList();
          const of = { ...values, instanceGrid: ValueCell.create({ ...grid, batchCount }) };
          mdb.cutSegment(of, ZeroCullSegment, mdb.prepare(undefined, 1, true, LodView()), spheres, cut, inView);
          const [l] = mdb.list;
          const out: number[] = [];
          for (let i = 0; i < l.count; ++i) {
            for (let k = 0; k < l.instanceCounts[i]; ++k) out.push(l.baseInstances[i] + k);
          }
          return out;
        };
        const byCells = draw(grid.batchCount);
        expect(byCells).toEqual(draw(0));
        expect(byCells.length).toBeGreaterThan(0);
        expect(byCells.length).toBeLessThan(count / 4);
      }
    }
  });

  it("draws the instances a cap's plane cuts without cells, in view alone where asked", () => {
    const { frustum, cameraPlane } = view(Vec3.create(0, 0, -100), Vec3.create(0, 0, 0));
    const distance = Plane3D.distanceToPoint(cameraPlane, Vec3.create(0, 0, 0));
    // at the plane in view, at it far aside, behind it in view
    const spheres = Float32Array.of(0, 0, 0, 2, 5000, 0, 0, 2, 0, 0, 40, 2);
    const few = {
      ...values,
      instanceCount: ValueCell.create(3),
      instanceGrid: ValueCell.create({ ...grid, batchCount: 0 }),
    };
    const cut = { plane: cameraPlane, frustum, distance, clipObjects: undefined, clipIndex: -1, frame: {} as never };
    const drawn = (inView: boolean) => {
      const mdb = createSegmentedMdbList();
      mdb.cutSegment(few, ZeroCullSegment, mdb.prepare(undefined, 1, true, LodView()), spheres, cut, inView);
      const [l] = mdb.list;
      return [l.count, l.baseInstances[0], l.instanceCounts[0]];
    };
    expect(drawn(true)).toEqual([1, 0, 1]);
    expect(drawn(false)).toEqual([1, 0, 2]);
  });

  it('draws the instances of a cell across the distance range or two levels of ranges one by one, with their spheres', () => {
    const eye = Vec3.create(60, 80, -40);
    const { frustum, cameraPlane } = view(eye, Vec3.create(95, 95, 95));
    const count = grid.cellOffsets[grid.cellCount];
    const spheres = new Float32Array(count * 4);
    for (let k = 0; k < count; ++k) {
      spheres.set(
        [grid.cellTransform[k * 16 + 12], grid.cellTransform[k * 16 + 13], grid.cellTransform[k * 16 + 14], 2],
        k * 4,
      );
    }
    const spreads = gridSpreads(grid);
    // boundaries within cells (20 Å): a range's end, and between two levels
    const end = Plane3D.distanceToPoint(cameraPlane, Vec3.create(90, 90, 90)) + 3.3;
    const boundary = end - 51.7;
    const s = Sphere3D();
    const distance = (k: number) => Plane3D.distanceToPoint(cameraPlane, Sphere3D.fromArray(s, spheres, k * 4).center);
    const inView = (k: number) => Frustum3D.intersectsSphere3D(frustum, Sphere3D.fromArray(s, spheres, k * 4));
    const drawnOf = (mdb: ReturnType<typeof createSegmentedMdbList>) =>
      mdb.list.map((l) => {
        const out: number[] = [];
        for (let i = 0; i < l.count; ++i) {
          for (let k = 0; k < l.instanceCounts[i]; ++k) out.push(l.baseInstances[i] + k);
        }
        return out.sort((a, b) => a - b);
      });
    const cull = (lodLevels: ValueCell<LodLevelsValue> | undefined, withSpheres: boolean) => {
      const mdb = createSegmentedMdbList();
      const v = { ...values, uLod: ValueCell.create(Vec4.create(0, end, 0, 0)), lodLevels };
      mdb.cullSegment(
        v,
        ZeroCullSegment,
        mdb.prepare(lodLevels, grid.cellCount, false, SpreadView()),
        cameraPlane,
        frustum,
        null,
        createGraphicsStats(),
        false,
        false,
        withSpheres ? () => spheres : undefined,
        withSpheres ? () => spreads : undefined,
      );
      return drawnOf(mdb);
    };

    // without levels: those within the range and in view, not the cells' whole
    const within: number[] = [];
    for (let k = 0; k < count; ++k) if (distance(k) - 2 <= end && distance(k) + 2 >= 0 && inView(k)) within.push(k);
    const byCell = cull(undefined, false)[0];
    const byInstance = cull(undefined, true)[0];
    // none lost of those within, none drawn past the range; fewer than by the cells
    for (const k of within) expect(byInstance).toContain(k);
    for (const k of byInstance) expect(distance(k) - 2).toBeLessThanOrEqual(end);
    expect(byInstance.length).toBeLessThan(byCell.length);
    expect(within.length).toBeGreaterThan(100);

    // levels of ranges: each at the one level of its nearest point times its factor (within a margin at the boundary)
    const value = Object.assign(
      [
        [0, boundary, 600, 1, 1, 0],
        [boundary, 1e7, 60, 1, 1, 600],
      ],
      { ranges: true },
    ) as unknown as LodLevelsValue;
    const levels = cull(ValueCell.create(value), true);
    const cells = cull(ValueCell.create(value), false);
    for (const k of within) {
      const nearest = Math.max(distance(k) - 2, 0) * spreads[k];
      const level = nearest < boundary ? 0 : 1;
      expect(levels[level]).toContain(k);
      if (Math.abs(nearest - boundary) > 0.2) expect(levels[1 - level]).not.toContain(k);
    }
    expect(levels[0].length).toBeGreaterThan(0);
    expect(levels[1].length).toBeGreaterThan(0);
    expect(levels[0].length + levels[1].length).toBeLessThan(cells[0].length + cells[1].length);
  });

  it("draws a level of ranges by its range of the indices: its first index after the segment's", () => {
    const { frustum, cameraPlane } = view(Vec3.create(95, 95, -300), Vec3.create(95, 95, 95));
    // a mesh's levels: 600 indices, then 60 from 600, then 6 from 660
    const value = Object.assign(
      [
        [0, 380, 600, 1, 1, 0],
        [380, 450, 60, 1, 1, 600],
        [450, 1e7, 6, 1, 1, 660],
      ],
      { ranges: true },
    ) as unknown as LodLevelsValue;
    const lodLevels = ValueCell.create(value);
    const mdb = createSegmentedMdbList();
    const segment = { first: 0, offset: 4000, instanceBase: 0 };
    mdb.cullSegment(
      { ...values, lodLevels },
      segment,
      mdb.prepare(lodLevels, grid.cellCount, true, SpreadView()),
      cameraPlane,
      frustum,
      null,
      createGraphicsStats(),
      false,
    );
    const reference = referenceDraws(grid, value, frustum, cameraPlane);
    mdb.list.forEach((l, j) => {
      expect(l.count).toBe(reference[j].length / 2);
      expect(l.count).toBeGreaterThan(0);
      for (let i = 0; i < l.count; ++i) {
        expect([l.counts[i], l.firsts[i], l.offsets[i]]).toEqual([value[j][2], value[j][5], 4000 + value[j][5]! * 4]);
      }
    });

    // without a grid: the level its sphere reaches by its range, not by all the indices at each
    const gridless = { ...values, lodLevels, instanceCellSize: ValueCell.create(0) };
    const whole = (center: Vec3, factor?: number) => {
      mdb.cullSegment(
        {
          ...gridless,
          instanceCount: factor === undefined ? gridless.instanceCount : ValueCell.create(1),
          boundingSphere: ValueCell.create(Sphere3D.create(center, 10)),
        },
        segment,
        mdb.prepare(lodLevels, 1, true, SpreadView()),
        cameraPlane,
        frustum,
        null,
        createGraphicsStats(),
        true,
        false,
        undefined,
        factor === undefined ? undefined : () => Float32Array.of(factor),
      );
      return mdb.list.map((l) => (l.count ? [l.counts[0], l.offsets[0], l.instanceCounts[0]] : []));
    };
    const instances = values.instanceCount.ref.value;
    expect(whole(Vec3.create(95, 95, -100))).toEqual([[600, 4000, instances], [], []]);
    // at every level its instances' spread reaches; one instance at its own factor's
    expect(whole(Vec3.create(95, 95, 115))).toEqual([
      [600, 4000, instances],
      [60, 4000 + 600 * 4, instances],
      [6, 4000 + 660 * 4, instances],
    ]);
    expect(whole(Vec3.create(95, 95, 115), 1)).toEqual([[], [60, 4000 + 600 * 4, 1], []]);
    expect(whole(Vec3.create(95, 95, 115), 0.75)).toEqual([[600, 4000, 1], [], []]);
    expect(whole(Vec3.create(95, 95, 115), 1.25)).toEqual([[], [], [6, 4000 + 660 * 4, 1]]);
    expect(whole(Vec3.create(95, 95, 320))).toEqual([[], [], [6, 4000 + 660 * 4, instances]]);

    // no view: every level's range of every instance (the vertex stage draws an instance at one of them)
    mdb.fullSegment(gridless, segment, mdb.prepare(lodLevels, 1, true, SpreadView()));
    expect(mdb.list.map((l) => [l.counts[0], l.offsets[0], l.instanceCounts[0]])).toEqual([
      [600, 4000, instances],
      [60, 4000 + 600 * 4, instances],
      [6, 4000 + 660 * 4, instances],
    ]);
  });

  it('culls a grid moved by a transient transform as its cells moved, and as before once it is the identity', () => {
    const { frustum, cameraPlane } = view(Vec3.create(95, 95, -300), Vec3.create(95, 95, 95));
    const level = [
      [0, 380, 600, 1],
      [380, 1e7, 60, 2],
    ] as unknown as LodLevelsValue;
    const lodLevels = ValueCell.create(level);
    // turned about y by 30° and moved half out of the view
    const transform = Mat4.mul(
      Mat4(),
      Mat4.fromTranslation(Mat4(), Vec3.create(150, 0, 0)),
      Mat4.fromRotation(Mat4(), Math.PI / 6, Vec3.create(0, 1, 0)),
    );
    const uObjectTransform = ValueCell.create(Mat4.clone(transform));
    const cull = () => {
      const mdb = createSegmentedMdbList();
      const prepared = mdb.prepare(lodLevels, grid.cellCount, false, SpreadView());
      mdb.cullSegment(
        { ...values, lodLevels, uObjectTransform },
        ZeroCullSegment,
        prepared,
        cameraPlane,
        frustum,
        null,
        createGraphicsStats(),
        false,
      );
      return mdb.list.map((l) => {
        const out: number[] = [];
        for (let i = 0; i < l.count; ++i) out.push(l.baseInstances[i], l.instanceCounts[i]);
        return out;
      });
    };
    // the reference: the cells' spheres moved one by one
    const movedSpheres = new Float32Array(grid.cellSpheres.length);
    const s = Sphere3D();
    for (let c = 0; c < grid.cellCount; ++c) {
      Sphere3D.toArray(
        Sphere3D.transform(s, Sphere3D.fromArray(s, grid.cellSpheres, c * 4), transform),
        movedSpheres,
        c * 4,
      );
    }
    const moved = referenceDraws({ ...grid, cellSpheres: movedSpheres }, level, frustum, cameraPlane);
    const unmoved = referenceDraws(grid, level, frustum, cameraPlane);
    expect(moved).not.toEqual(unmoved);
    expect(cull()).toEqual(moved);

    ValueCell.update(uObjectTransform, Mat4.identity());
    expect(cull()).toEqual(unmoved);
  });

  // clip objects without a clipping layer cull the cells and batches they clip whole, from classes cached per grid and
  // clip version; the ghost pass's lists (`clipGhost`) the other way round: what the clip objects reach
  it('leaves out what clip objects clip whole, as the cells give it, and follows a clip change; the ghost what they reach', () => {
    const { frustum, cameraPlane } = view(Vec3.create(95, 95, -300), Vec3.create(95, 95, 95));
    const level = [[0, 1e7, 600, 1]] as unknown as LodLevelsValue;
    const lodLevels = ValueCell.create(level);
    const clip = (y: number, angle: number) =>
      Clip.getClip({
        variant: 'pixel',
        objects: [
          {
            type: 'plane',
            invert: false,
            position: Vec3.create(95, y, 95),
            rotation: { axis: Vec3.create(1, 0, 0), angle },
            scale: Vec3.create(1, 1, 1),
            transform: Mat4.identity(),
          },
        ],
      } as Clip.Props).objects;
    const clipObjects = ValueCell.create(clip(95, 20));
    const clipped: CullValues = {
      ...values,
      lodLevels,
      dClipObjects: ValueCell.create(true),
      dClipping: ValueCell.create(false),
      clipObjects,
    };
    const cull = (v: CullValues, clipGhost = false) => {
      const mdb = createSegmentedMdbList();
      const prepared = mdb.prepare(lodLevels, grid.cellCount, false, SpreadView());
      mdb.cullSegment(
        v,
        ZeroCullSegment,
        prepared,
        cameraPlane,
        frustum,
        null,
        createGraphicsStats(),
        false,
        clipGhost,
      );
      const out: number[] = [];
      for (let i = 0; i < mdb.list[0].count; ++i) out.push(mdb.list[0].baseInstances[i], mdb.list[0].instanceCounts[i]);
      return out;
    };
    const instances = (draws: number[]) => draws.reduce((sum, v, i) => (i % 2 ? sum + v : sum), 0);

    const all = cull({ ...values, lodLevels });
    const half = cull(clipped);
    expect(half).toEqual(referenceDraws(grid, level, frustum, cameraPlane, clipObjects.ref.value)[0]);
    expect(instances(half)).toBeLessThan(instances(all) * 0.8);
    expect(instances(half)).toBeGreaterThan(0);

    // the ghost: the cells the plane reaches (clipped whole or cut), each cell in one list or both (cut)
    const ghost = cull(clipped, true);
    const none = Clip.SphereClass.None;
    expect(ghost).toEqual(referenceDraws(grid, level, frustum, cameraPlane, clipObjects.ref.value, none)[0]);
    expect(instances(ghost)).toBeGreaterThan(0);
    expect(instances(ghost)).toBeLessThan(instances(all));
    expect(instances(ghost) + instances(half)).toBeGreaterThanOrEqual(instances(all));

    // the same objects moved (a new version): classified again
    Object.assign(clipObjects.ref.value, clip(40, -30));
    ValueCell.update(clipObjects, clipObjects.ref.value);
    const moved = cull(clipped);
    expect(moved).toEqual(referenceDraws(grid, level, frustum, cameraPlane, clipObjects.ref.value)[0]);
    expect(moved).not.toEqual(half);

    // with a clipping layer (its flags exempt groups) nothing is culled by the clip objects, for the ghost neither
    expect(cull({ ...clipped, dClipping: ValueCell.create(true) })).toEqual(all);
    expect(cull({ ...clipped, dClipping: ValueCell.create(true) }, true)).toEqual(all);
  });

  // instance clipping tests an instance's center: the cells' and batches' spheres shrunk to their centers
  it('culls by the instance centers for instance clipping', () => {
    const { frustum, cameraPlane } = view(Vec3.create(95, 95, -300), Vec3.create(95, 95, 95));
    const lodLevels = ValueCell.create([[0, 1e7, 600, 1]] as unknown as LodLevelsValue);
    // above y 94 clipped: the cells of the rows at 100 and 110 (centered at 105, 11 away) reach it with their spheres
    // (radius 12.1), not with their centers (10.1 less the instances' radius)
    const objects = Clip.getClip({
      variant: 'instance',
      objects: [
        {
          type: 'plane',
          invert: false,
          position: Vec3.create(95, 94, 95),
          rotation: { axis: Vec3.create(1, 0, 0), angle: 0 },
          scale: Vec3.create(1, 1, 1),
          transform: Mat4.identity(),
        },
      ],
    } as Clip.Props).objects;
    const clipped = (variant: 'pixel' | 'instance'): CullValues => ({
      ...values,
      lodLevels,
      dClipObjects: ValueCell.create(true),
      dClipping: ValueCell.create(false),
      clipObjects: ValueCell.create(objects),
      dClipVariant: ValueCell.create(variant),
      invariantBoundingSphere: ValueCell.create(Sphere3D.create(Vec3(), 2)),
    });
    const drawn = (v: CullValues) => {
      const mdb = createSegmentedMdbList();
      const prepared = mdb.prepare(lodLevels, grid.cellCount, false, SpreadView());
      mdb.cullSegment(v, ZeroCullSegment, prepared, cameraPlane, frustum, null, createGraphicsStats(), false);
      const slots = new Uint8Array(grid.cellOffsets[grid.cellCount]);
      const l = mdb.list[0];
      for (let i = 0; i < l.count; ++i) slots.fill(1, l.baseInstances[i], l.baseInstances[i] + l.instanceCounts[i]);
      return slots;
    };
    const pixel = drawn(clipped('pixel'));
    const instance = drawn(clipped('instance'));
    const count = (slots: Uint8Array) => slots.reduce((sum, v) => sum + v, 0);
    expect(count(instance)).toBeLessThan(count(pixel));
    // every instance left out has its center clipped (the view holds them all)
    const center = Vec3();
    for (let i = 0; i < instance.length; ++i) {
      if (instance[i]) continue;
      Vec3.fromArray(center, grid.cellTransform, i * 16 + 12);
      expect(center[1]).toBeGreaterThanOrEqual(94);
    }
  });
});

describe('the marked instances of a segment', () => {
  const lists = (mdb: ReturnType<typeof createSegmentedMdbList>) =>
    mdb.list.map((l) => {
      const out: number[] = [];
      for (let i = 0; i < l.count; ++i) out.push(l.counts[i], l.baseInstances[i], l.instanceCounts[i]);
      return out;
    });
  // 100 instances 10 Å apart along z, of spheres of radius 2; the last far to the side
  const transforms = new Float32Array(100 * 16);
  for (let k = 0; k < 100; ++k) {
    Mat4.toArray(Mat4.fromTranslation(Mat4(), Vec3.create(k === 99 ? 1000 : 0, 0, k * 10)), transforms, k * 16);
  }
  const sphere = Sphere3D.create(Vec3(), 2);
  const positions = Uint32Array.from({ length: 100 }, (_, k) => k);
  const counts = new Uint32Array(100);
  counts.set([1, 3, 2], 5);
  counts[70] = 1;
  counts[99] = 1;
  const segment = { first: 0, offset: 0, instanceBase: 1000 };
  const { frustum, cameraPlane } = view(Vec3.create(0, 0, -10), Vec3.create(0, 0, 100));
  const values = (cellSize: number): CullValues => ({
    drawCount: ValueCell.create(6000),
    instanceCount: ValueCell.create(100),
    uLod: ValueCell.create(Vec4()),
    instanceGrid: ValueCell.create({ ...createGrid(), cellSize }),
    instanceCellSize: ValueCell.create(cellSize),
    boundingSphere: ValueCell.create(Sphere3D()),
  });

  it('draws the marked instances in view at the levels they reach, runs joined', () => {
    const lodLevels = ValueCell.create([
      [0, 100, 600, 1],
      [100, 1e7, 60, 2],
    ] as unknown as LodLevelsValue);
    const mdb = createSegmentedMdbList();
    const prepared = mdb.prepare(lodLevels, 4, true, SpreadView());
    mdb.markedSegment(
      values(20),
      segment,
      prepared,
      counts,
      positions,
      matrices(transforms),
      sphere,
      cameraPlane,
      frustum,
    );
    // 5 to 7 at 60 to 80 Å, 70 at 710 Å; 99 outside the view. The levels over the instances' spread (`LevelSpread`):
    // 7 at the second too, its sphere within the first's end over the least factor
    expect(lists(mdb)).toEqual([
      [600, 1005, 3],
      [60, 1007, 1, 60, 1070, 1],
    ]);
  });

  it('reads the counts by the instance ids of the draw order', () => {
    // the ids in reverse (as a grid reorders them), the transforms with them: draw position k holds instance 99 - k
    const reversed = Uint32Array.from({ length: 100 }, (_, k) => 99 - k);
    const reorderedTransforms = new Float32Array(100 * 16);
    for (let k = 0; k < 100; ++k) reorderedTransforms.set(transforms.subarray((99 - k) * 16, (100 - k) * 16), k * 16);
    const mdb = createSegmentedMdbList();
    mdb.prepare(undefined, 4, false, SpreadView());
    mdb.markedSegment(
      values(20),
      segment,
      undefined,
      counts,
      reversed,
      matrices(reorderedTransforms),
      sphere,
      cameraPlane,
      frustum,
    );
    // by id: 5 to 7 at 94 to 92, 70 at 29; 99 at 0 outside the view
    expect(lists(mdb)).toEqual([[6000, 1094, 1, 6000, 1093, 1, 6000, 1092, 1, 6000, 1029, 1]]);
  });

  it('draws a gridless segment at full detail, without levels at once', () => {
    const lodLevels = [[0, 1e7, 60, 1]] as unknown as LodLevelsValue;
    const mdb = createSegmentedMdbList();
    mdb.prepare(ValueCell.create(lodLevels), 4, true, SpreadView());
    mdb.markedSegment(
      values(0),
      segment,
      lodLevels,
      counts,
      positions,
      matrices(transforms),
      sphere,
      cameraPlane,
      frustum,
    );
    expect(lists(mdb)).toEqual([[6000, 1005, 3, 6000, 1070, 1]]);

    mdb.prepare(undefined, 4, false, SpreadView());
    mdb.markedSegment(
      values(0),
      segment,
      undefined,
      counts,
      positions,
      matrices(transforms),
      sphere,
      cameraPlane,
      frustum,
    );
    expect(lists(mdb)).toEqual([[6000, 1005, 3, 6000, 1070, 1]]);
  });
});

describe('instance positions', () => {
  it('inverts the ids of the draw order, again where the cell changed', () => {
    const instances = ValueCell.create(Float32Array.of(2, 0, 3, 1));
    const positions = createInstancePositions();
    expect(Array.from(positions(instances, 4))).toEqual([1, 3, 0, 2]);
    instances.ref.value.set([0, 1, 2, 3]);
    // unchanged cell: kept
    expect(Array.from(positions(instances, 4))).toEqual([1, 3, 0, 2]);
    ValueCell.update(instances, instances.ref.value);
    expect(Array.from(positions(instances, 4))).toEqual([0, 1, 2, 3]);
  });
});

describe('instance spreads', () => {
  it("hashes the float32 rows the vertex stage reads, not a pose's double translation", () => {
    // a pose whose translation (position - center) is a hair under 1/8 Å in doubles, 1/8 Å in float32
    const poses = {
      kind: 'poses',
      count: 1,
      positions: Float32Array.of(1, 1, 1),
      center: Vec3.create(0.875 + 1e-12, 0.875 + 1e-12, 0.875 + 1e-12),
    } as const;
    const exact = 0.125 - 1e-12;
    const rows = InstanceTransforms.writeAffineRows(poses, 0, 1, new Float32Array(12));
    expect(rows[3]).toBe(0.125);
    // the two straddle the line: their factors differ
    expect(getLevelSpread(exact, exact, exact)).not.toBe(getLevelSpread(0.125, 0.125, 0.125));
    const spreads = setInstanceSpreads(new Float32Array(1), poses, 1);
    expect(spreads[0]).toBe(Math.fround(getLevelSpread(rows[3], rows[7], rows[11])));
  });
});

/** `transforms` (16 floats an instance) as the culler reads them */
function matrices(transforms: Float32Array) {
  return InstanceTransforms.ofMatrices(transforms, transforms.length / 16);
}
