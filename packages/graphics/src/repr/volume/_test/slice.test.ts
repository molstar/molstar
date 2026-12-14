/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Ludovic Autin <autin@scripps.edu>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { OrderedSet, Interval } from '@molstar/core/data/int';
import { Grid, Volume } from '@molstar/model/model/volume';
import { Mat4, Tensor, Vec3 } from '@molstar/core/math/linear-algebra';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Image } from '@molstar/graphics/geo/geometry/image/image';
import { CustomProperties } from '@molstar/model/model/custom-property';
import {
  applySliceGroupIntervals,
  applySliceObjectLoci,
  createImage,
  getSliceParams,
  type SliceProps,
} from '../slice.js';
import { createPeriodicVolume } from '../util.js';

function createTestVolume(instanceCount: number, periodic = false, stats: Grid['stats'] = Grid.One.stats): Volume {
  return {
    grid: periodic ? { ...Grid.One, periodicity: 'xyz', stats } : { ...Grid.One, stats },
    instances: Array.from({ length: instanceCount }, () => ({ transform: Mat4.identity() })),
    sourceData: { kind: 'test', name: 'test', data: {} } as any,
    customProperties: new CustomProperties(),
    _propertyData: Object.create(null),
    _localPropertyData: Object.create(null),
  };
}

describe('slice helpers', () => {
  it('applies object loci as displayed plane intervals for contiguous instances', () => {
    const volume = createTestVolume(4);
    const loci = Volume.Loci(volume, OrderedSet.ofBounds(1, 3) as OrderedSet<Volume.InstanceIndex>);
    const intervals: Array<[number, number]> = [];

    const changed = applySliceObjectLoci(loci, volume, 5, (interval) => {
      intervals.push([Interval.start(interval), Interval.end(interval)]);
      return true;
    });

    expect(changed).toBe(true);
    expect(intervals).toEqual([[5, 15]]);
  });

  it('applies object loci per displayed instance for discontiguous selections', () => {
    const volume = createTestVolume(4);
    const loci = Volume.Loci(volume, OrderedSet.ofSortedArray([0, 2]) as OrderedSet<Volume.InstanceIndex>);
    const intervals: Array<[number, number]> = [];

    const changed = applySliceObjectLoci(loci, volume, 5, (interval) => {
      intervals.push([Interval.start(interval), Interval.end(interval)]);
      return true;
    });

    expect(changed).toBe(true);
    expect(intervals).toEqual([
      [0, 5],
      [10, 15],
    ]);
  });

  it('collapses periodic object loci to the single displayed slice plane', () => {
    const volume = createTestVolume(4, true);
    const loci = Volume.Loci(volume, OrderedSet.ofBounds(1, 3) as OrderedSet<Volume.InstanceIndex>);
    const intervals: Array<[number, number]> = [];

    const changed = applySliceObjectLoci(loci, volume, 6, (interval) => {
      intervals.push([Interval.start(interval), Interval.end(interval)]);
      return true;
    });

    expect(changed).toBe(true);
    expect(intervals).toEqual([[0, 6]]);
  });

  it('batches contiguous slice pixels into minimal intervals', () => {
    const intervals: Array<[number, number]> = [];

    const changed = applySliceGroupIntervals([1, 2, 3, 7, 8, 10], 5, (interval) => {
      intervals.push([Interval.start(interval), Interval.end(interval)]);
      return true;
    });

    expect(changed).toBe(true);
    expect(intervals).toEqual([
      [6, 9],
      [12, 14],
      [15, 16],
    ]);
  });
});

const N = [9, 10, 11] as const;
const Cell = Vec3.create(4, 2, 7);

/** A grid of 0 with 1 at `Cell`, its grid points placed by `transform` */
function createPeakVolume(transform: Mat4, periodic = false): Volume {
  const space = Tensor.Space([...N], [2, 0, 1], Float32Array);
  const data = space.create();
  space.set(data, Cell[0], Cell[1], Cell[2], 1);
  const volume = createTestVolume(1, periodic);
  const grid: Grid = {
    ...volume.grid,
    transform: { kind: 'matrix', matrix: transform },
    cells: Tensor.create(space, data),
    stats: { min: 0, max: 1, mean: 0, sigma: 1 },
  };
  return { ...volume, grid };
}

const scaled = (edge: number) => Mat4.fromScaling(Mat4(), Vec3.create(edge, edge, edge));
/** axes of 3, 4 and 5 Å, oblique, from a point off the origin */
const Skewed = Mat4.fromBasis(
  Mat4(),
  Vec3.create(3, 0, 0),
  Vec3.create(-2, Math.sqrt(12), 0),
  Vec3.create(1, 2, Math.sqrt(20)),
);
Mat4.setTranslation(Skewed, Vec3.create(7, -3, 2));
const Grids = { '1 Å': scaled(1), '10 Å': scaled(10), skewed: Skewed };

async function createSlice(volume: Volume, props: Partial<SliceProps>) {
  const all = { ...PD.getDefaultValues(getSliceParams({} as any, volume)), ...props } as SliceProps;
  const theme = { color: { granularity: 'uniform', color: () => Color(0xffffff) } } as any;
  return createImage({} as any, volume, -1, theme, all);
}

/** The slices through `Cell`: along a grid axis, by a frame, by a plane oblique to all axes */
function getSlices(transform: Mat4): Partial<SliceProps>[] {
  const at = (x: number, y: number, z: number) => Vec3.transformMat4(Vec3(), Vec3.create(x, y, z), transform);
  const diagonal = Vec3.distance(at(0, 0, 0), at(N[0], N[1], N[2]));
  // from the middle of the grid, along its z
  const edge = Vec3.distance(at(0, 0, 0), at(0, 0, 1));
  return [
    { mode: 'grid', dimension: { name: 'x', params: Cell[0] } },
    { mode: 'grid', dimension: { name: 'y', params: Cell[1] } },
    { mode: 'grid', dimension: { name: 'z', params: Cell[2] } },
    { mode: 'frame', axis: 'c', offset: ((Cell[2] - (N[2] - 1) / 2) * edge) / (diagonal / 2) },
    { mode: 'plane', plane: { point: at(Cell[0], Cell[1], Cell[2]), normal: Vec3.create(1, 2, -0.5) } },
  ];
}

/** The position of a texel's centre on the image's quad (`QuadUvs`, the texels flipped) */
function getTexelPosition(image: Image, i: number) {
  const { width, height } = image.imageTexture.ref.value;
  const q = image.cornerBuffer.ref.value;
  const u = ((i % width) + 0.5) / width;
  const w = (Math.floor(i / width) + 0.5) / height;
  return Vec3.create(
    ...([0, 1, 2].map((a) => q[a] + u * (q[a + 6] - q[a]) + w * (q[a + 3] - q[a])) as [number, number, number]),
  );
}

function getCorners(image: Image) {
  const q = image.cornerBuffer.ref.value;
  return [0, 1, 2, 3].map((k) => Vec3.fromArray(Vec3(), q, 3 * k));
}

const getMapping = (image: Image) => image.meta.mapping as { instance: Int16Array; cell: Uint32Array };

describe('the cells of a slice', () => {
  for (const [grid, transform] of Object.entries(Grids))
    for (const mode of ['grid', 'frame', 'plane']) {
      const name = `${mode}, ${grid}`;
      const slices = getSlices(transform).filter((p) => p.mode === mode);
      const toGrid = Mat4.invert(Mat4(), transform);

      it(`are drawn at their grid points: ${name}`, async () => {
        const volume = createPeakVolume(transform);
        const { space } = volume.grid.cells;
        for (const props of slices) {
          const image = await createSlice(volume, props);
          const what = `${props.mode} ${props.dimension?.name ?? ''}`;
          const { cell } = getMapping(image);
          const groups = image.groupTexture.ref.value.array;
          const peak = space.dataOffset(Cell[0], Cell[1], Cell[2]);
          let drawn = 0;
          for (let i = 0; i < cell.length; ++i) {
            const g = Vec3.transformMat4(Vec3(), getTexelPosition(image, i), toGrid);
            const inside = [0, 1, 2].every((a) => g[a] > -0.5 && g[a] < N[a] - 0.5);
            if (!inside) continue;
            // every texel inside the box has its nearest cell
            expect(
              groups.subarray(4 * i, 4 * i + 4).some((b) => b !== 0),
              `${what}: no cell at ${g}`,
            ).toBe(true);
            const c = space.getCoords(cell[i], [0, 0, 0]);
            for (let a = 0; a < 3; ++a) expect(Math.abs(c[a] - g[a]), `${what}: ${c} at ${g}`).toBeLessThan(0.501);
            if (cell[i] === peak) drawn += 1;
          }
          expect(drawn, what).toBeGreaterThan(0);
          // the brightest texel is the peak's, within a texel of its grid point
          const values = image.valueTexture.ref.value.array;
          let brightest = 0;
          for (let i = 0; i < values.length; ++i) if (values[i] > (values[brightest] || 0)) brightest = i;
          expect(values[brightest], what).toBeGreaterThan(props.mode === 'grid' ? 0.999 : 0.2);
          const at = Vec3.transformMat4(Vec3(), getTexelPosition(image, brightest), toGrid);
          expect(Vec3.distance(at, Cell), `${what}: at ${at}`).toBeLessThan(props.mode === 'grid' ? 1e-4 : 1);
        }
      });

      it(`are whole up to the outer ones, none trimmed: ${name}`, async () => {
        const volume = createPeakVolume(transform);
        for (const props of slices) {
          const image = await createSlice(volume, props);
          const corners = getCorners(image).map((p) => Vec3.transformMat4(Vec3(), p, toGrid));
          if (props.mode === 'grid') {
            const axis = { x: 0, y: 1, z: 2 }[props.dimension!.name as 'x' | 'y' | 'z'];
            expect(image.trimType.ref.value).toBe(0);
            for (let a = 0; a < 3; ++a) {
              const along = corners.map((c) => c[a]);
              expect(Math.min(...along)).toBeCloseTo(a === axis ? Cell[a] : -0.5, 3);
              expect(Math.max(...along)).toBeCloseTo(a === axis ? Cell[a] : N[a] - 0.5, 3);
            }
          } else {
            // the box cut out of the plane, and a quad around all of it: a point of the plane in the box is on the quad
            for (let a = 0; a < 3; ++a) {
              expect(image.trimCenter.ref.value[a] - image.trimScale.ref.value[a] / 2).toBeCloseTo(-0.5, 5);
              expect(image.trimCenter.ref.value[a] + image.trimScale.ref.value[a] / 2).toBeCloseTo(N[a] - 0.5, 5);
            }
            const [c0, c1, c2] = getCorners(image);
            const e1 = Vec3.sub(Vec3(), c1, c0);
            const e2 = Vec3.sub(Vec3(), c2, c0);
            const normal = Vec3.normalize(Vec3(), Vec3.cross(Vec3(), e1, e2));
            const side = Vec3.magnitude(e1);
            expect(side).toBeCloseTo(Vec3.magnitude(e2), 3);
            const inPlane = (p: Vec3) => {
              const d = Vec3.sub(Vec3(), p, c0);
              return [Vec3.dot(d, e1) / side ** 2, Vec3.dot(d, e2) / side ** 2, Vec3.dot(d, normal)];
            };
            // the box's corners projected on the plane
            for (let k = 0; k < 8; ++k) {
              const g = Vec3.create(k & 1 ? N[0] - 0.5 : -0.5, k & 2 ? N[1] - 0.5 : -0.5, k & 4 ? N[2] - 0.5 : -0.5);
              const [s, t] = inPlane(Vec3.transformMat4(g, g, transform));
              for (const x of [s, t]) {
                expect(x).toBeGreaterThan(-1e-4);
                expect(x).toBeLessThan(1 + 1e-4);
              }
            }
            // and within the sphere the canvas culls by, a texel at most the smallest cell edge
            const edges = Mat4.getScaling(Vec3(), transform);
            const { width } = image.imageTexture.ref.value;
            expect(side / width).toBeLessThanOrEqual(Math.min(...edges) + 1e-4);
            expect(side / width).toBeGreaterThan(Math.min(...edges) * 0.9);
          }
          const { center, radius } = image.boundingSphere;
          for (const p of props.mode === 'grid' ? getCorners(image) : []) {
            expect(Vec3.distance(center, p)).toBeLessThanOrEqual(radius + 1e-3);
          }
        }
      });
    }

  it('of a periodic volume are placed alike over its range', async () => {
    const single = createPeakVolume(scaled(10), true);
    // two unit cells along x
    const second = Mat4.fromTranslation(Mat4(), Vec3.create(10 * N[0], 0, 0));
    const volume = { ...single, instances: [{ transform: Mat4.identity() }, { transform: second }] };
    const { space } = volume.grid.cells;
    const peak = space.dataOffset(Cell[0], Cell[1], Cell[2]);
    const at = Vec3.create(10 * (Cell[0] + N[0]), 10 * Cell[1], 10 * Cell[2]);
    for (const props of [
      { mode: 'grid', dimension: { name: 'z', params: Cell[2] } },
      { mode: 'plane', plane: { point: at, normal: Vec3.create(0, 0, 1) } },
    ] as Partial<SliceProps>[]) {
      const image = await createSlice(volume, props);
      const { instance, cell } = getMapping(image);
      const found: number[] = [];
      for (let i = 0; i < cell.length; ++i) {
        if (cell[i] !== peak || instance[i] !== 1) continue;
        found.push(Vec3.distance(getTexelPosition(image, i), at) / 10);
      }
      expect(found.length, props.mode).toBeGreaterThan(0);
      expect(Math.min(...found), props.mode).toBeLessThan(0.71);
      expect(Math.max(...found), props.mode).toBeLessThan(0.71);
    }
  });

  it("of a periodic volume are placed from the grid's origin, along its axes", async () => {
    const volume = createPeakVolume(Skewed, true);
    const { space } = volume.grid.cells;
    const peak = space.dataOffset(Cell[0], Cell[1], Cell[2]);
    const at = Vec3.transformMat4(Vec3(), Cell, Skewed);
    const image = await createSlice(volume, { mode: 'grid', dimension: { name: 'z', params: Cell[2] } });
    const i = getMapping(image).cell.indexOf(peak);
    expect(Vec3.distance(getTexelPosition(image, i), at)).toBeLessThan(1e-3);

    // a range from the second unit cell along y
    const range = createPeriodicVolume(volume, Vec3.create(0, 1, 0), Vec3.create(1, 2, 1));
    const first = Vec3.transformMat4(Vec3(), Vec3(), Grid.getGridToCartesianTransform(range.grid));
    const expected = Vec3.transformMat4(Vec3(), Vec3.create(0, N[1], 0), Skewed);
    expect(Vec3.distance(first, expected)).toBeLessThan(1e-3);
  });

  it('of a grid one cell thick are drawn in every mode', async () => {
    const at = Vec3.create(5, 8, 0);
    for (const axis of [0, 1, 2]) {
      // the thin axis x, y or z
      const turn = (v: readonly [number, number, number]) =>
        Vec3.create(v[(2 - axis + 0) % 3], v[(2 - axis + 1) % 3], v[(2 - axis + 2) % 3]);
      const dimensions = turn([12, 13, 1]);
      const peak = turn([at[0], at[1], at[2]]);
      expect(dimensions[axis]).toBe(1);
      const base = createPeakVolume(scaled(10));
      const space = Tensor.Space([...dimensions], [2, 1, 0], Float32Array);
      const data = space.create();
      space.set(data, peak[0], peak[1], peak[2], 1);
      const volume = { ...base, grid: { ...base.grid, cells: Tensor.create(space, data) } };
      const normal = Vec3.create(axis === 0 ? 1 : 0, axis === 1 ? 1 : 0, axis === 2 ? 1 : 0);
      for (const props of [
        { mode: 'grid', dimension: { name: 'xyz'[axis], params: 0 } },
        { mode: 'grid', dimension: { name: `relative${'XYZ'[axis]}`, params: 1 } },
        { mode: 'frame', axis: 'abc'[axis], offset: 0 },
        { mode: 'plane', plane: { point: Vec3(), normal } },
      ] as Partial<SliceProps>[]) {
        const what = `${props.mode}, ${'xyz'[axis]}`;
        const image = await createSlice(volume, props);
        const { cell } = getMapping(image);
        const values = image.valueTexture.ref.value.array;
        const trim = image.trimType.ref.value !== 0;
        const cells = new Set<number>();
        let brightest = -1;
        for (let i = 0; i < cell.length; ++i) {
          const g = Vec3.scale(Vec3(), getTexelPosition(image, i), 0.1);
          if (trim) {
            const { ref: center } = image.trimCenter;
            const { ref: scale } = image.trimScale;
            if ([0, 1, 2].some((a) => Math.abs(g[a] - center.value[a]) > scale.value[a] / 2)) continue;
          }
          expect(Number.isNaN(values[i]), what).toBe(false);
          // on the layer, not on the box's face
          expect(Math.abs(g[axis]), what).toBeLessThan(1e-3);
          cells.add(cell[i]);
          if (brightest < 0 || values[i] > values[brightest]) brightest = i;
        }
        expect(cells.size, what).toBe(12 * 13);
        expect(cell[brightest], what).toBe(space.dataOffset(peak[0], peak[1], peak[2]));
        expect(values[brightest], what).toBeGreaterThan(0.2);
      }
    }
  });

  it('are sampled by texels larger than a short cell edge where they would be too many', async () => {
    const transform = Mat4.fromScaling(Mat4(), Vec3.create(100, 100, 0.1));
    const image = await createSlice(createPeakVolume(transform), {
      mode: 'plane',
      plane: { point: Vec3.create(100 * Cell[0], 100 * Cell[1], 0.1 * Cell[2]), normal: Vec3.create(0, 0, 1) },
    });
    const { width, height } = image.imageTexture.ref.value;
    expect([width, height]).toEqual([2048, 2048]);
    // still over the box
    const corners = getCorners(image);
    expect(Vec3.distance(corners[0], corners[1])).toBeGreaterThan(Math.hypot(900, 1000));
  });
});
