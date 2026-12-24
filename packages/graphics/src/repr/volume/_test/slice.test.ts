/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Ludovic Autin <autin@scripps.edu>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { OrderedSet, Interval } from '@molstar/core/data/int';
import { Grid, Volume } from '@molstar/model/model/volume';
import { Mat4, Tensor, Vec3 } from '@molstar/core/math/linear-algebra';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Image, MaxLayerEntries } from '@molstar/graphics/geo/geometry/image/image';
import { LocationIterator } from '@molstar/graphics/geo/util/location-iterator';
import { NullLocation } from '@molstar/model/model/location';
import { Visual } from '@molstar/graphics/repr/visual';
import { createTransform } from '@molstar/graphics/geo/geometry/transform-data';
import { CustomProperties } from '@molstar/model/model/custom-property';
import {
  applySliceGroupIntervals,
  applySliceObjectLoci,
  createImage,
  getGpuFallback,
  getSlab,
  getSliceParams,
  SliceRepresentation,
  type SliceProps,
} from '../slice.js';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { isBounded, itWithin } from '@molstar/test-harness/timing';
import { MarkerAction } from '@molstar/core/util/marker-action';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { ImageValues } from '@molstar/graphics/gl/renderable/image';
import { ColorTheme } from '@molstar/graphics/theme/color';
import { VolumeValueColorThemeProvider } from '@molstar/graphics/theme/color/volume-value';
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

/** A context of filtered half-float 3d textures that keep nothing */
function createGraphics(capabilities: object = {}) {
  const textures: { destroy: ReturnType<typeof vi.fn> }[] = [];
  const graphics = {
    capabilities: { texture3d: true, halfFloatTexture: true, halfFloatTextureLinear: true, ...capabilities },
    resources: {
      limits: { max3dTextureSize: 2048 },
      ownsTexture: (t: never) => textures.includes(t),
      texture: () => {
        const texture = { define: () => {}, loadLayers: () => {}, destroy: vi.fn() };
        textures.push(texture);
        return texture;
      },
    },
  } as unknown as GraphicsContext;
  return { graphics, textures };
}

const UniformTheme = { color: { granularity: 'uniform', color: () => Color(0xffffff) } } as any;

describe("a slice from the grid's texture", () => {
  it('is drawn where the GPU can, else by the texels, saying why', () => {
    const volume = createPeakVolume(Skewed);
    const { graphics } = createGraphics();
    const on = { tryUseGpu: true };
    expect(getGpuFallback(volume, on, UniformTheme, graphics)).toBeUndefined();
    expect(getGpuFallback(volume, { tryUseGpu: false }, UniformTheme, graphics)).toBe('tryUseGpu is off');
    expect(getGpuFallback(volume, on, UniformTheme, undefined)).toBe('no graphics context');
    expect(getGpuFallback(volume, on, UniformTheme, createGraphics({ texture3d: false }).graphics)).toBe(
      'no 3d textures',
    );
    expect(getGpuFallback(volume, on, UniformTheme, createGraphics({ halfFloatTextureLinear: false }).graphics)).toBe(
      'no filtered half-float textures',
    );
    const vertex = { color: { granularity: 'vertex', color: () => Color(0) } } as any;
    expect(getGpuFallback(volume, on, vertex, graphics)).toBe('a color theme other than uniform or by value');
    const direct = { color: { granularity: 'direct', palette: ColorTheme.Palette([Color(0)], 'interpolate') } } as any;
    expect(getGpuFallback(volume, on, direct, graphics)).toBeUndefined();
    // two unit cells along x
    const single = createPeakVolume(scaled(10), true);
    const second = Mat4.fromTranslation(Mat4(), Vec3.create(10 * N[0], 0, 0));
    const periodic = { ...single, instances: [{ transform: Mat4.identity() }, { transform: second }] };
    expect(getGpuFallback(periodic, on, UniformTheme, graphics)).toBe('a periodic volume');
    const small = { ...graphics, resources: { ...graphics.resources, limits: { max3dTextureSize: 2 * N[0] - 2 } } };
    expect(getGpuFallback(volume, on, UniformTheme, small as GraphicsContext)).toBe(
      'a side over half the largest 3d texture',
    );
  });

  for (const [grid, transform] of Object.entries(Grids))
    it(`has the texels' quad, its places in the grid and a lattice of reads at the texels' centres: ${grid}`, async () => {
      const volume = createPeakVolume(transform);
      const toGrid = Mat4.invert(Mat4(), transform);
      for (const props of getSlices(transform)) {
        const what = `${props.mode} ${props.dimension?.name ?? ''}`;
        const texels = await createSlice(volume, props);
        const all = { ...PD.getDefaultValues(getSliceParams({} as any, volume)), ...props } as SliceProps;
        const ctx = { runtime: SyncRuntimeContext, graphics: createGraphics().graphics } as any;
        const image = await createImage(ctx, volume, -1, UniformTheme, all);
        expect([texels.source.ref.value, image.source.ref.value]).toEqual(['texels', 'volume']);
        expect(image.meta.mapping).toBeUndefined();
        expect(image.isoLevel.ref.value).toBe(texels.isoLevel.ref.value);
        expect(Array.from(image.gridStrides.ref.value)).toEqual(Array.from(Tensor.strides(volume.grid.cells.space)!));

        const corners = getCorners(image);
        getCorners(texels).forEach((c, k) => expect(Vec3.distance(c, corners[k]), what).toBeLessThan(1e-3));
        const positions = image.gridPositionBuffer.ref.value;
        const uvs = image.uvBuffer.ref.value;
        const at = (k: number) => Vec3.fromArray(Vec3(), positions, 3 * k);
        for (let k = 0; k < 4; ++k) {
          const g = Vec3.transformMat4(Vec3(), corners[k], toGrid);
          expect(Vec3.distance(g, at(k)), what).toBeLessThan(1e-3);
        }
        // a step of the lattice is the step of the reads
        for (const k of [1, 2, 3]) {
          const expected = Vec3.scaleAndAdd(
            Vec3(),
            Vec3.scale(Vec3(), image.gridStepU.ref.value, uvs[2 * k] - uvs[0]),
            image.gridStepV.ref.value,
            uvs[2 * k + 1] - uvs[1],
          );
          expect(Vec3.distance(expected, Vec3.sub(Vec3(), at(k), at(0))), what).toBeLessThan(1e-3);
        }
        if (props.mode === 'grid') {
          // a lattice point at each grid point: the uvs are grid coordinates
          expect(
            [...uvs].every((u) => Number.isInteger(u + 0.5)),
            what,
          ).toBe(true);
        } else {
          // one at each texel's centre: half a texel inside the quad's edges
          const { width } = texels.imageTexture.ref.value;
          expect([uvs[0], uvs[2]], what).toEqual([-0.5, width - 0.5]);
        }
      }
    });

  it('moved, writes its cells: its marks, colours and render object kept; without the GPU, makes the texels', async () => {
    const volume = createPeakVolume(Skewed);
    const { graphics, textures } = createGraphics();
    const repr = SliceRepresentation({ graphics } as any, getSliceParams);
    const props = { ...PD.getDefaultValues(getSliceParams({} as any, volume)), ...getSlices(Skewed)[3] };
    await repr.createOrUpdate(props, volume).run();
    const [object] = repr.renderObjects;
    const values = object.values as ImageValues;
    expect(values.dImageSource.ref.value).toBe('volume');
    // a group a cell
    expect(values.uGroupCount.ref.value).toBe(N[0] * N[1] * N[2]);
    const cell = volume.grid.cells.space.dataOffset(Cell[0], Cell[1], Cell[2]);
    const loci = Volume.Cell.Loci(volume, [
      { indices: OrderedSet.ofSingleton(cell as Volume.CellIndex), instances: OrderedSet.ofSingleton(0 as never) },
    ]);
    expect(repr.mark(loci, MarkerAction.Select)).toBe(true);
    const marker = values.tMarker.ref.value;
    const color = values.uColor.ref.version;
    const corners = values.aGridPosition.ref.value;

    await repr.createOrUpdate({ ...props, offset: props.offset! + 0.1 }, volume).run();
    expect(repr.renderObjects[0]).toBe(object);
    expect(values.tMarker.ref.value).toBe(marker);
    expect(marker.array[cell]).toBeGreaterThan(0);
    expect(values.uColor.ref.version).toBe(color);
    expect(values.aGridPosition.ref.value).not.toBe(corners);
    expect(textures.length).toBe(1);

    // a slab, its radius scrubbed: uniforms
    const slab = (radius: number) =>
      ({ name: 'angstrom', params: { radius, aggregation: 'mean' } }) as SliceProps['slab'];
    await repr.createOrUpdate({ ...props, slab: slab(2) }, volume).run();
    const count = values.uSlabCount.ref.value;
    await repr.createOrUpdate({ ...props, slab: slab(4) }, volume).run();
    expect(repr.renderObjects[0]).toBe(object);
    expect(values.tMarker.ref.value).toBe(marker);
    expect([count, values.uSlabCount.ref.value]).toEqual([2 * Math.ceil(2 / 1.5) + 1, 2 * Math.ceil(4 / 1.5) + 1]);

    await repr.createOrUpdate({ ...props, tryUseGpu: false }, volume).run();
    expect((repr.renderObjects[0].values as ImageValues).dImageSource.ref.value).toBe('texels');
    // the texture let go once the texels are drawn
    expect(textures[0].destroy).toHaveBeenCalledTimes(1);
    repr.destroy();
  });

  it('by value without the GPU, has the palette indices of its values over the domain (`volume-value`)', async () => {
    const volume = createPeakVolume(scaled(1));
    const theme = {
      color: VolumeValueColorThemeProvider.factory(
        { volume, locationKinds: ['position-location', 'direct-location'] },
        {
          ...PD.getDefaultValues(VolumeValueColorThemeProvider.getParams({ volume })),
          domain: { name: 'custom', params: [0, 0.5] },
        } as any,
      ),
    } as any;
    expect(theme.color.granularity).toBe('direct');
    const all = {
      ...PD.getDefaultValues(getSliceParams({} as any, volume)),
      mode: 'grid',
      dimension: { name: 'z', params: Cell[2] },
      tryUseGpu: false,
    } as SliceProps;
    const image = await createImage({} as any, volume, -1, theme, all);
    const { array, width } = image.imageTexture.ref.value;
    const index = (i: number) => (array[4 * i] << 16) | (array[4 * i + 1] << 8) | array[4 * i + 2];
    // the texel of the peak's cell (its value 1, past the domain's end) and of a cell of 0
    const peak = Cell[1] * width + Cell[0];
    expect(index(peak)).toBe(ColorTheme.PaletteScale);
    expect(index(0)).toBe(0);
  });

  itWithin('moves its plane at 256³ in a few uniforms and corners', async (within) => {
    const n = isBounded(within) ? 256 : 32;
    const space = Tensor.Space([n, n, n], [2, 1, 0], Float32Array);
    const data = space.create();
    for (let i = 0; i < data.length; ++i) data[i] = Math.sin(i / 7);
    const volume: Volume = {
      ...createTestVolume(1),
      grid: { ...Grid.One, cells: Tensor.create(space, data), stats: { min: -1, max: 1, mean: 0, sigma: 1 } },
    };
    const repr = SliceRepresentation({ graphics: createGraphics().graphics } as any, getSliceParams);
    const props = { ...PD.getDefaultValues(getSliceParams({} as any, volume)), mode: 'frame' as const };
    await repr.createOrUpdate(props, volume).run();
    // 0.05 ms measured (Apple M4); the image made on the CPU took 48 ms
    for (const offset of [0.1, 0.2, 0.3])
      await within(2, () => repr.createOrUpdate({ ...props, offset }, volume).run());
    repr.destroy();
  });
});

describe('the slab of a slice', () => {
  const z = Vec3.create(0, 0, 1);

  it('has a sample a slice or each half edge, 63 at most: a mean spreads them, a maximum ends', () => {
    const grid = createPeakVolume(scaled(2)).grid;
    const length = (slab: { step: Vec3 }) => Vec3.magnitude(slab.step);
    const of = (name: 'slices' | 'angstrom', radius: number, aggregation: 'mean' | 'max' | 'min' = 'mean') =>
      ({ name, params: { radius, aggregation } }) as SliceProps['slab'];
    expect(getSlab(grid, { name: 'off', params: {} } as SliceProps['slab'], z).count).toBe(0);
    // grid mode: the cell's own in each layer
    const layers = getSlab(grid, of('slices', 2), z, 2);
    expect([layers.count, layers.atCell, [...layers.step]]).toEqual([5, true, [0, 0, 1]]);
    // a slice a smallest edge (2 Å) thick, in grid coordinates
    const slices = getSlab(grid, of('slices', 3), z);
    expect([slices.count, slices.atCell, length(slices)]).toEqual([7, false, 1]);
    // 4 Å each side: a sample each 1 Å
    const near = getSlab(grid, of('angstrom', 4), z);
    expect([near.count, length(near)]).toEqual([9, 0.5]);
    // grid mode by Å: about the cell's grid point too
    expect(getSlab(grid, of('angstrom', 4), z, 2).atCell).toBe(true);
    // 100 Å: a mean spreads 63 samples over it; a maximum ends at 31 half edges
    expect([getSlab(grid, of('angstrom', 100), z).count, length(getSlab(grid, of('angstrom', 100), z))]).toEqual([
      63,
      100 / 31 / 2,
    ]);
    const max = getSlab(grid, of('angstrom', 100, 'max'), z);
    expect([max.count, length(max)]).toEqual([63, 0.5]);
  });

  it('by slices in grid mode is the aggregate of the layers from the array, exactly; a sample past a face not counted', async () => {
    const volume = createPeakVolume(Skewed);
    const { space, data } = volume.grid.cells;
    for (let i = 0; i < data.length; ++i) (data as Float32Array)[i] = Math.sin(i * 0.37) * 3;
    const stats = { min: Infinity, max: -Infinity, mean: 0, sigma: 1 };
    for (const v of data as Float32Array) [stats.min, stats.max] = [Math.min(stats.min, v), Math.max(stats.max, v)];
    const ramp = { ...volume, grid: { ...volume.grid, stats } };
    const layer = 1;
    for (const aggregation of ['mean', 'max', 'min'] as const) {
      const image = await createSlice(ramp, {
        mode: 'grid',
        dimension: { name: 'z', params: layer },
        slab: { name: 'slices', params: { radius: 2, aggregation } },
      });
      const values = image.valueTexture.ref.value.array;
      for (const [ix, iy] of [
        [0, 0],
        [3, 5],
        [N[0] - 1, N[1] - 1],
      ]) {
        // layers -1 (none), 0 to 3
        const layers = [0, 1, 2, 3].map((k) => (space.get(data, ix, iy, k) - stats.min) / (stats.max - stats.min));
        const expected =
          aggregation === 'max'
            ? Math.max(...layers)
            : aggregation === 'min'
              ? Math.min(...layers)
              : layers.reduce((a, b) => a + b) / layers.length;
        expect(values[iy * N[0] + ix], `${aggregation} at ${ix} ${iy}`).toBe(Math.fround(expected));
      }
    }
  });

  it('by Å reaches as far as its radius along the true normal', async () => {
    const volume = createPeakVolume(scaled(1));
    const peakOf = async (props: Partial<SliceProps>) => {
      const image = await createSlice(volume, props);
      const values = image.valueTexture.ref.value.array;
      let best = 0;
      for (const v of values) if (v > best) best = v;
      return best;
    };
    // 3 cells above the peak: its value reaches a cell around it
    const above = { mode: 'grid', dimension: { name: 'z', params: Cell[2] + 3 } } as Partial<SliceProps>;
    const max = (radius: number) =>
      ({ name: 'angstrom', params: { radius, aggregation: 'max' } }) as SliceProps['slab'];
    expect(await peakOf({ ...above, slab: max(1.9) })).toBe(0);
    expect(await peakOf({ ...above, slab: max(2.5) })).toBeCloseTo(0.5, 5);
    // a plane: the same, along its normal
    const plane = {
      mode: 'plane',
      plane: { point: Vec3.create(Cell[0], Cell[1], Cell[2] + 3), normal: Vec3.create(0, 0, 1) },
    } as Partial<SliceProps>;
    expect(await peakOf({ ...plane, slab: max(1.9) })).toBe(0);
    // its texels a cell apart in the plane, not over the peak: less of it
    expect(await peakOf({ ...plane, slab: max(2.5) })).toBeGreaterThan(0.1);
  });
});

describe('the marks and layers of a slice', () => {
  it('keeps its count of marks: a mark and its clearing read the cells they change alone', async () => {
    const volume = createPeakVolume(Skewed);
    const repr = SliceRepresentation({ graphics: createGraphics().graphics } as any, getSliceParams);
    const props = { ...PD.getDefaultValues(getSliceParams({} as any, volume)), ...getSlices(Skewed)[2] };
    await repr.createOrUpdate(props, volume).run();
    const values = repr.renderObjects[0].values as ImageValues & { markedCount: { ref: { value: number } } };
    const cells = N[0] * N[1] * N[2];
    const loci = (...indices: number[]) =>
      Volume.Cell.Loci(volume, [
        {
          indices: OrderedSet.ofSortedArray(indices as Volume.CellIndex[]),
          instances: OrderedSet.ofSingleton(0 as never),
        },
      ]);
    expect(values.markedCount.ref.value).toBe(0);
    expect(repr.mark(loci(3, 7, 9), MarkerAction.Highlight)).toBe(true);
    expect([values.markedCount.ref.value, values.markerAverage.ref.value]).toEqual([3, 3 / cells]);
    // the clearing of a hover: the cells it changes read, the average the count's
    const array = values.tMarker.ref.value.array;
    // a byte no mark wrote: a pass over the cells would count it
    array[cells - 1] = 2;
    expect(repr.mark(loci(7), MarkerAction.RemoveHighlight)).toBe(true);
    expect([values.markedCount.ref.value, values.markerAverage.ref.value]).toEqual([2, 2 / cells]);
    expect(repr.mark(loci(3, 9), MarkerAction.RemoveHighlight)).toBe(true);
    expect([values.markedCount.ref.value, values.markerAverage.ref.value, values.markerStatus.ref.value]).toEqual([
      0, 0, 0,
    ]);
    expect(array.findIndex((m) => m !== 0)).toBe(cells - 1);
    array[cells - 1] = 0;
    // markers made again (the texels' groups): none marked
    expect(repr.mark(loci(3), MarkerAction.Select)).toBe(true);
    await repr.createOrUpdate({ ...props, tryUseGpu: false }, volume).run();
    expect((repr.renderObjects[0].values as typeof values).markedCount.ref.value).toBe(0);
    repr.destroy();
  });

  it(`has its layers by cell up to ${MaxLayerEntries} cells and instances, by instance past them`, () => {
    const image = Image.createEmpty();
    const props = PD.getDefaultValues(Image.Params);
    const theme = { color: { granularity: 'uniform', color: () => Color(0) }, size: {} } as any;
    const of = (groups: number, instances: number) => {
      const it = LocationIterator(groups, instances, 1, () => NullLocation);
      const transform = createTransform(new Float32Array(16 * instances), instances, undefined, 0, 0);
      const values = Image.Utils.createValues(image, transform, it, theme, props);
      return [values.uInstanceGranularity.ref.value, Visual.isLayerByInstance(values as never)];
    };
    // markers by cell either way (below `instanceGranularity`'s own threshold)
    expect(of(MaxLayerEntries, 1)).toEqual([false, false]);
    expect(of(MaxLayerEntries / 2, 2)).toEqual([false, false]);
    expect(of(MaxLayerEntries / 2 + 1, 2)).toEqual([false, true]);
  });

  it('applies a layer by cell to its cells', async () => {
    const volume = createPeakVolume(Skewed);
    const repr = SliceRepresentation({ graphics: createGraphics().graphics } as any, getSliceParams);
    await repr.createOrUpdate({ ...PD.getDefaultValues(getSliceParams({} as any, volume)) }, volume).run();
    const cell = volume.grid.cells.space.dataOffset(Cell[0], Cell[1], Cell[2]);
    const loci = Volume.Cell.Loci(volume, [
      { indices: OrderedSet.ofSingleton(cell as Volume.CellIndex), instances: OrderedSet.ofSingleton(0 as never) },
    ]);
    repr.setState({ overpaint: { layers: [{ loci, color: Color(0xff0000), clear: false }] } } as never);
    const { tOverpaint } = repr.renderObjects[0].values as ImageValues;
    expect(tOverpaint.ref.value.array.length).toBeGreaterThanOrEqual(4 * N[0] * N[1] * N[2]);
    expect(Array.from(tOverpaint.ref.value.array.subarray(4 * cell, 4 * cell + 4))).toEqual([255, 0, 0, 255]);
    repr.destroy();
  });

  it('of a state without `slab` or `tryUseGpu` takes their defaults, drawn from the texture as the texels', async () => {
    const volume = createPeakVolume(Skewed);
    const params = getSliceParams({} as any, volume);
    const {
      slab: _slab,
      tryUseGpu: _tryUseGpu,
      ...saved
    } = {
      ...PD.getDefaultValues(params),
      ...getSlices(Skewed)[3],
    } as SliceProps;
    const loaded = PD.normalizeParams(params, saved, 'all') as SliceProps;
    expect(loaded).toEqual({ ...saved, slab: { name: 'off', params: {} }, tryUseGpu: true });
    // the image as before; drawn from the texture, the same plane
    const texels = await createSlice(volume, { ...loaded, tryUseGpu: false });
    const ctx = { runtime: SyncRuntimeContext, graphics: createGraphics().graphics } as any;
    const image = await createImage(ctx, volume, -1, UniformTheme, loaded);
    expect(image.source.ref.value).toBe('volume');
    getCorners(texels).forEach((c, k) => expect(Vec3.distance(c, getCorners(image)[k])).toBeLessThan(1e-3));
  });
});

describe('the interpolation of a slice', () => {
  it('under a slab draws the texels whole, as the shader draws a slab a lattice point', async () => {
    const volume = createPeakVolume(Skewed);
    const defaults = PD.getDefaultValues(getSliceParams({} as any, volume));
    const slab = { name: 'slices', params: { radius: 1, aggregation: 'mean' } } as SliceProps['slab'];
    const interpolation = async (props: Partial<SliceProps>) => {
      const repr = SliceRepresentation({ graphics: createGraphics().graphics } as any, getSliceParams);
      await repr.createOrUpdate({ ...defaults, ...props }, volume).run();
      const values = repr.renderObjects[0].values as ImageValues;
      const result = [values.dImageSource.ref.value, values.dInterpolation.ref.value];
      repr.destroy();
      return result;
    };
    expect(defaults.interpolation).toBe('bspline');
    expect(await interpolation({ tryUseGpu: false })).toEqual(['texels', 'bspline']);
    expect(await interpolation({ tryUseGpu: false, slab })).toEqual(['texels', 'nearest']);
    // the shader reads a slab linearly whatever the define; its cubic is for the plane alone
    expect(await interpolation({ slab })).toEqual(['volume', 'bspline']);
  });

  it('nearest, has at each texel the value of the cell its centre is nearest, in frame and plane modes', async () => {
    const volume = createPeakVolume(Skewed);
    const { space, data } = volume.grid.cells;
    for (let i = 0; i < data.length; ++i) (data as Float32Array)[i] = 0.5 + 0.5 * Math.sin(i * 0.37);
    const toGrid = Mat4.invert(Mat4(), Skewed);
    for (const props of getSlices(Skewed).filter((p) => p.mode !== 'grid')) {
      const image = await createSlice(volume, { ...props, interpolation: 'nearest' });
      const values = image.valueTexture.ref.value.array;
      const { cell } = getMapping(image);
      let checked = 0;
      for (let i = 0; i < values.length; ++i) {
        const g = Vec3.transformMat4(Vec3(), getTexelPosition(image, i), toGrid);
        if (![0, 1, 2].every((a) => g[a] > -0.5 && g[a] < N[a] - 0.5)) continue;
        const nearest = [0, 1, 2].map((a) => Math.floor(g[a] + 0.5 - 1e-3));
        const offset = space.dataOffset(nearest[0], nearest[1], nearest[2]);
        expect(cell[i], `${props.mode}: the cell at ${g}`).toBe(offset);
        expect(values[i], `${props.mode}: the value at ${g}`).toBe(Math.fround(data[offset]));
        checked += 1;
      }
      expect(checked, props.mode).toBeGreaterThan(20);
    }
  });

  it('updated live to another interpolation has the texels of one built with it', async () => {
    const volume = createPeakVolume(Skewed);
    const { data } = volume.grid.cells;
    for (let i = 0; i < data.length; ++i) (data as Float32Array)[i] = 0.5 + 0.5 * Math.sin(i * 0.37);
    const defaults = PD.getDefaultValues(getSliceParams({} as any, volume));
    const props = { ...defaults, ...getSlices(Skewed)[3], tryUseGpu: false } as SliceProps;
    const build = async (interpolation: SliceProps['interpolation'], repr?: ReturnType<typeof SliceRepresentation>) => {
      repr ??= SliceRepresentation({ graphics: createGraphics().graphics } as any, getSliceParams);
      await repr.createOrUpdate({ ...props, interpolation }, volume).run();
      return repr;
    };
    const texels = (repr: ReturnType<typeof SliceRepresentation>) => {
      const values = repr.renderObjects[0].values as ImageValues;
      return [values.dInterpolation.ref.value, Array.from(values.tValueTex.ref.value.array)];
    };
    const live = await build('bspline');
    for (const interpolation of ['nearest', 'bspline'] as const) {
      await build(interpolation, live);
      const fresh = await build(interpolation);
      expect(texels(live), interpolation).toEqual(texels(fresh));
      fresh.destroy();
    }
    live.destroy();
  });
});

describe('the layers of a slice laid out again', () => {
  it('as its texels change in number, are those of one built with them', async () => {
    const volume = createPeakVolume(Skewed);
    const defaults = PD.getDefaultValues(getSliceParams({} as any, volume));
    // two layers through the cell: 10 × 11 cells, then 9 × 10
    const [first, second] = [getSlices(Skewed)[0], getSlices(Skewed)[2]];
    const cell = volume.grid.cells.space.dataOffset(Cell[0], Cell[1], Cell[2]);
    const loci = Volume.Cell.Loci(volume, [
      { indices: OrderedSet.ofSingleton(cell as Volume.CellIndex), instances: OrderedSet.ofSingleton(0 as never) },
    ]);
    const overpaint = { layers: [{ loci, color: Color(0xff0000), clear: false }] };
    const build = async (slice: Partial<SliceProps>, repr?: ReturnType<typeof SliceRepresentation>) => {
      const fresh = !repr;
      repr ??= SliceRepresentation({ graphics: createGraphics().graphics } as any, getSliceParams);
      await repr.createOrUpdate({ ...defaults, ...slice, tryUseGpu: false } as SliceProps, volume).run();
      if (fresh) repr.setState({ overpaint } as never);
      return repr;
    };
    const layers = (repr: ReturnType<typeof SliceRepresentation>) => {
      const values = repr.renderObjects[0].values as ImageValues;
      const count = values.uGroupCount.ref.value * values.instanceCount.ref.value;
      return [count, Array.from(values.tOverpaint.ref.value.array.subarray(0, 4 * count))];
    };
    const live = await build(first);
    const before = live.renderObjects[0];
    const [count] = layers(live);
    await build(second, live);
    // the same render object, its texels other in number
    expect(live.renderObjects[0]).toBe(before);
    expect(layers(live)[0]).not.toBe(count);
    const fresh = await build(second);
    expect(layers(live)).toEqual(layers(fresh));
    expect(layers(live)[1].some((v) => v === 255)).toBe(true);
    live.destroy();
    fresh.destroy();
  });
});
