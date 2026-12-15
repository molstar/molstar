/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { Mat4, Tensor, Vec3 } from '@molstar/core/math/linear-algebra';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { DefaultCanvas3DParams } from '@molstar/graphics/canvas3d/canvas3d';
import { IsosurfaceRepresentationProvider } from '@molstar/graphics/repr/volume/isosurface';
import type { VolumeRepresentation } from '@molstar/graphics/repr/volume/representation';
import { SliceRepresentationProvider } from '@molstar/graphics/repr/volume/slice';
import type { ImageValues } from '@molstar/graphics/gl/renderable/image';
import { Vec2, Vec4 } from '@molstar/core/math/linear-algebra';
import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { now } from '@molstar/core/util/now';
import { CustomProperties } from '@molstar/model/model/custom-property';
import { Volume } from '@molstar/model/model/volume';
import type { HeadlessPluginContext } from '@molstar/plugin-headless/context';
import { DefaultPluginSpec } from '@molstar/plugin/default-spec';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

const Size = 128;
const N = 12;
const Peak = Vec3.create(4, 2, 7);
/** An oblique grid of about 10 Å a cell */
const Transform = Mat4.fromBasis(Mat4(), Vec3.create(10, 0, 0), Vec3.create(-3, 9, 0), Vec3.create(0, 0, 10));

function createPeakVolume(dimensions = [N, N, N], peak = Peak, transform = Transform): Volume {
  const space = Tensor.Space(dimensions, [2, 1, 0], Float32Array);
  const data = space.create();
  space.set(data, peak[0], peak[1], peak[2], 1);
  return {
    grid: {
      transform: { kind: 'matrix', matrix: transform },
      cells: Tensor.create(space, data),
      stats: { min: 0, max: 1, mean: 0, sigma: 1 },
    },
    instances: [{ transform: Mat4.identity() }],
    sourceData: { kind: 'test', name: 'test', data: {} } as never,
    customProperties: new CustomProperties(),
    _propertyData: Object.create(null),
    _localPropertyData: Object.create(null),
  };
}

/**
 * Where two images differ most, for a failure's message: the worst pixel with both images' values around it (5 × 5,
 * rows top down), and how often each offset of the image's within two pixels matches a pixel best (a shift of one
 * image against the other shows as one offset winning)
 */
function describeDifference(cpu: ArrayLike<number>, gpu: ArrayLike<number>, near: number[]) {
  const worst = near.indexOf(Math.max(...near));
  const [x, y] = [worst % Size, Math.floor(worst / Size)];
  const around = (image: ArrayLike<number>) => {
    const rows: string[] = [];
    for (let dy = -2; dy <= 2; ++dy) {
      const row: number[] = [];
      for (let dx = -2; dx <= 2; ++dx) {
        const [u, v] = [x + dx, y + dy];
        row.push(u >= 0 && v >= 0 && u < Size && v < Size ? image[v * Size + u] : -1);
      }
      rows.push(row.join(' '));
    }
    return rows.join(' / ');
  };
  const offsets = new Map<string, number>();
  for (let i = 0; i < gpu.length; ++i) {
    if (!gpu[i]) continue;
    const [px, py] = [i % Size, Math.floor(i / Size)];
    let best = 256;
    let at = '';
    for (let dy = -2; dy <= 2; ++dy)
      for (let dx = -2; dx <= 2; ++dx) {
        const [u, v] = [px + dx, py + dy];
        if (u < 0 || v < 0 || u >= Size || v >= Size) continue;
        const d = Math.abs(gpu[i] - cpu[v * Size + u]) + 0.01 * (Math.abs(dx) + Math.abs(dy));
        if (d < best) [best, at] = [d, `${dx},${dy}`];
      }
    offsets.set(at, (offsets.get(at) ?? 0) + 1);
  }
  const top = [...offsets].sort((a, b) => b[1] - a[1]).slice(0, 5);
  const over = near.filter((d) => d > 1).length;
  return `worst ${near[worst]} at ${x},${y}, ${over} over 1; image ${around(cpu)}; GPU ${around(gpu)}; best offsets ${top.map(([k, n]) => `${k}:${n}`).join(' ')}`;
}

describe.skipIf(!WebGPU.module)('a volume slice on WebGPU', () => {
  let plugin: HeadlessPluginContext;

  beforeAll(async () => {
    if (!WebGPU.module) return;
    plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
    await plugin.init();
    const canvas = plugin.canvas3d!;
    canvas.setProps({ renderer: { ...canvas.props.renderer, backgroundColor: Color(0x000000) } });
    plugin.renderer.imagePass.setProps({
      multiSample: { ...DefaultCanvas3DParams.multiSample, mode: 'off' },
      renderer: canvas.props.renderer,
    });
  });
  afterAll(() => plugin?.dispose());

  /** The red channel of what `repr` draws in the view, as drawn: no edge smoothed */
  async function imageOf(repr: VolumeRepresentation<never>, view: () => void) {
    const canvas = plugin.canvas3d!;
    canvas.add(repr);
    canvas.commit(true);
    view();
    const { data } = await plugin.getImageRaw(
      { width: Size, height: Size },
      {
        antialiasing: { name: 'off', params: {} },
      },
    );
    canvas.remove(repr);
    canvas.commit(true);
    return Array.from({ length: Size * Size }, (_, i) => data[4 * i]);
  }

  /** The middle of what `repr` draws in the canvas's view, weighted by brightness, in pixels */
  async function middleOf(repr: VolumeRepresentation<never>, view: () => void) {
    const canvas = plugin.canvas3d!;
    canvas.add(repr);
    canvas.commit(true);
    view();
    const { data } = await plugin.getImageRaw({ width: Size, height: Size });
    canvas.remove(repr);
    canvas.commit(true);
    let sum = 0;
    let x = 0;
    let y = 0;
    for (let i = 0; i < Size * Size; ++i) {
      const w = data[4 * i];
      if (w < 40) continue;
      sum += w;
      x += w * (i % Size);
      y += w * Math.floor(i / Size);
    }
    expect(sum).toBeGreaterThan(0);
    return [x / sum, y / sum];
  }

  const sourceOf = (repr: VolumeRepresentation<never>) =>
    (repr.renderObjects[0].values as ImageValues).dImageSource.ref.value;

  async function create(
    volume: Volume,
    provider: typeof SliceRepresentationProvider | typeof IsosurfaceRepresentationProvider,
    props: object,
  ) {
    const ctx = { graphics: plugin.canvas3d!.graphics, ...plugin.representation.volume.themes };
    const repr = provider.factory(ctx as never, provider.getParams as never) as VolumeRepresentation<never>;
    await repr
      .createOrUpdate({ ...PD.getDefaultValues(provider.getParams(ctx as never, volume)), ...props } as never, volume)
      .run();
    return repr;
  }

  it("draws a cell where the cell's isosurface is", { tags: ['medium'] }, async () => {
    const { canvas3d } = plugin;
    const volume = createPeakVolume();
    const peak = Vec3.transformMat4(Vec3(), Peak, Transform);
    const basis = [0, 1, 2].map((a) => Vec3.create(Transform[4 * a], Transform[4 * a + 1], Transform[4 * a + 2]));
    for (const [name, a, b, c] of [
      ['x', 0, 1, 2],
      ['y', 1, 2, 0],
      ['z', 2, 0, 1],
    ] as const) {
      const normal = Vec3.normalize(Vec3(), Vec3.cross(Vec3(), basis[b], basis[c]));
      const view = () =>
        canvas3d!.camera.setState(
          {
            mode: 'orthographic',
            target: peak,
            position: Vec3.scaleAndAdd(Vec3(), peak, normal, 100),
            up: Vec3.normalize(Vec3(), basis[b]),
            radius: 60,
            radiusMax: 400,
          },
          0,
        );
      const isosurface = await create(volume, IsosurfaceRepresentationProvider, {
        isoValue: Volume.IsoValue.absolute(0.5),
      });
      const expected = await middleOf(isosurface, view);
      isosurface.destroy();
      // from the grid's texture and by the image's texels
      for (const tryUseGpu of [true, false]) {
        const slice = await create(volume, SliceRepresentationProvider, {
          dimension: { name, params: Peak[a] },
          tryUseGpu,
        });
        expect(sourceOf(slice)).toBe(tryUseGpu ? 'volume' : 'texels');
        const at = await middleOf(slice, view);
        slice.destroy();
        // half a cell is about 3 pixels
        for (const k of [0, 1]) {
          expect(Math.abs(at[k] - expected[k]), `${name}, ${tryUseGpu}: ${at} for ${expected}`).toBeLessThan(1);
        }
      }
    }
  });

  it('draws a grid one cell thick in every mode', { tags: ['medium'] }, async () => {
    const { canvas3d } = plugin;
    const cell = Vec3.create(4, 2, 0);
    // from where a plane on the box's face falls off it by rounding
    const flat = Mat4.setTranslation(Mat4.fromScaling(Mat4(), Vec3.create(10, 10, 10)), Vec3.create(0, 0, -71.7));
    const volume = createPeakVolume([N, N, 1], cell, flat);
    const peak = Vec3.transformMat4(Vec3(), cell, flat);
    const view = () =>
      canvas3d!.camera.setState(
        {
          mode: 'orthographic',
          target: peak,
          position: Vec3.scaleAndAdd(Vec3(), peak, Vec3.unitZ, 100),
          up: Vec3.clone(Vec3.unitY),
          radius: 60,
          radiusMax: 400,
        },
        0,
      );
    for (const props of [
      { mode: 'grid', dimension: { name: 'z', params: 0 } },
      { mode: 'frame', axis: 'c', offset: 0 },
      { mode: 'plane', plane: { point: peak, normal: Vec3.create(0, 0, 1) } },
    ]) {
      for (const tryUseGpu of [true, false]) {
        const slice = await create(volume, SliceRepresentationProvider, { ...props, tryUseGpu });
        const at = await middleOf(slice, view);
        slice.destroy();
        for (const k of [0, 1]) {
          expect(Math.abs(at[k] + 0.5 - Size / 2), `${props.mode}, ${tryUseGpu}: ${at}`).toBeLessThan(1);
        }
      }
    }
  });

  it("draws from the grid's texture what the image draws, picked by cell, moved without a new image", {
    tags: ['medium'],
  }, async () => {
    const canvas = plugin.canvas3d!;
    const volume = createPeakVolume();
    const peak = Vec3.transformMat4(Vec3(), Peak, Transform);
    const view = () =>
      canvas.camera.setState(
        {
          mode: 'orthographic',
          target: peak,
          position: Vec3.scaleAndAdd(Vec3(), peak, Vec3.unitZ, 100),
          up: Vec3.clone(Vec3.unitY),
          radius: 60,
          radiusMax: 400,
        },
        0,
      );
    // the frame's offset: a fraction of half the box's diagonal, from its middle (5.5 cells along c)
    const halfDiagonal = Vec3.magnitude(Vec3.transformMat4(Vec3(), Vec3.create(N, N, N), Transform)) / 2;
    const cases = [
      { mode: 'grid', dimension: { name: 'z', params: Peak[2] } },
      { mode: 'frame', axis: 'c', offset: ((Peak[2] - (N - 1) / 2) * 10) / halfDiagonal },
      { mode: 'plane', plane: { point: peak, normal: Vec3.create(0, 0, 1) } },
    ];
    for (const props of cases) {
      const cpu = await create(volume, SliceRepresentationProvider, { ...props, tryUseGpu: false });
      const expected = await middleOf(cpu, view);
      cpu.destroy();

      const gpu = await create(volume, SliceRepresentationProvider, props);
      expect(sourceOf(gpu)).toBe('volume');
      const at = await middleOf(gpu, view);
      for (const k of [0, 1])
        expect(Math.abs(at[k] - expected[k]), `${props.mode}: ${at} for ${expected}`).toBeLessThan(1);

      // the cell under the pointer: the one whose grid point is nearest the place picked, as the image's
      const pickCell = async (repr: VolumeRepresentation<never>) => {
        canvas.add(repr);
        canvas.commit(true);
        view();
        // off the middle of the box, a cell's edge: about 0.4 cells
        const { width, height } = canvas.camera.viewport;
        const middle = Vec2.create(Math.floor(width / 2) + 5, Math.floor(height / 2) + 5);
        canvas.requestDraw();
        let hit = canvas.identify(middle);
        for (let i = 0; i < 50 && hit === 'pending'; ++i) {
          await new Promise((resolve) => setTimeout(resolve, 10));
          hit = canvas.identify(middle);
        }
        canvas.remove(repr);
        canvas.commit(true);
        if (!hit || hit === 'pending') throw new Error(`${props.mode}: nothing picked`);
        const loci = repr.getLoci(hit.id);
        expect(Volume.Cell.isLoci(loci), props.mode).toBe(true);
        const { indices } = (loci as Volume.Cell.Loci).elements[0];
        expect(OrderedSet.size(indices)).toBe(1);
        const g = Vec3.transformMat4(Vec3(), hit.position, Mat4.invert(Mat4(), Transform));
        // the place read back is a pixel's (one of the coarser pick's): within a few hundredths of a cell
        const cell = OrderedSet.getAt(indices, 0);
        const [x, y, z] = [cell % N, Math.floor(cell / N) % N, Math.floor(cell / N / N)];
        for (const [k, c] of [x, y, z].entries()) expect(Math.abs(c - g[k]), props.mode).toBeLessThan(0.55);
        return cell;
      };
      const picked = await pickCell(gpu);
      const image = await create(volume, SliceRepresentationProvider, { ...props, tryUseGpu: false });
      expect(await pickCell(image)).toBe(picked);
      image.destroy();

      // moved: its marks and textures kept, the corners written
      const [object] = gpu.renderObjects;
      const values = object.values as ImageValues;
      const marker = values.tMarker.ref.value;
      const corners = values.aGridPosition.ref.value;
      const moved =
        props.mode === 'grid'
          ? { dimension: { name: 'z', params: Peak[2] - 3 } }
          : props.mode === 'frame'
            ? { offset: (props.offset as number) - 30 / halfDiagonal }
            : { plane: { point: Vec3.add(Vec3(), peak, Vec3.create(0, 0, -30)), normal: Vec3.create(0, 0, 1) } };
      await gpu.createOrUpdate(moved as never).run();
      expect(gpu.renderObjects[0]).toBe(object);
      expect(values.tMarker.ref.value).toBe(marker);
      expect(values.aGridPosition.ref.value).not.toBe(corners);
      expect(values.aGridPosition.ref.value[2]).toBeCloseTo(corners[2] - 3, 4);
      gpu.destroy();
    }
  });

  it('takes a slab together as the image does, a cubic too, at a face as well', { tags: ['medium'] }, async () => {
    // values of no pattern, a skewed grid
    const volume = createPeakVolume();
    const data = volume.grid.cells.data as Float32Array;
    for (let i = 0; i < data.length; ++i) data[i] = 0.5 + 0.5 * Math.sin(i * 0.37);
    const middle = Vec3.transformMat4(Vec3(), Vec3.create(5.5, 5.5, 3), Transform);
    const view = () =>
      plugin.canvas3d!.camera.setState(
        {
          mode: 'orthographic',
          target: middle,
          position: Vec3.scaleAndAdd(Vec3(), middle, Vec3.unitZ, 100),
          up: Vec3.clone(Vec3.unitY),
          radius: 60,
          radiusMax: 400,
        },
        0,
      );
    const slab = (name: string, radius: number, aggregation: string) => ({ name, params: { radius, aggregation } });
    const plane = { mode: 'plane', plane: { point: middle, normal: Vec3.create(0.2, -0.1, 1) } };
    const cases: [string, object][] = [
      // the layer next to a face: samples past it not counted
      ['grid, slices, mean', { mode: 'grid', dimension: { name: 'z', params: 1 }, slab: slab('slices', 2, 'mean') }],
      ['grid, slices, max', { mode: 'grid', dimension: { name: 'z', params: 1 }, slab: slab('slices', 3, 'max') }],
      ['grid, Å, min', { mode: 'grid', dimension: { name: 'z', params: 1 }, slab: slab('angstrom', 12, 'min') }],
      // on the face
      [
        'grid at the face, slices, mean',
        { mode: 'grid', dimension: { name: 'z', params: 0 }, slab: slab('slices', 2, 'mean') },
      ],
      ['plane, Å, mean', { ...plane, slab: slab('angstrom', 12, 'mean') }],
      ['plane, slices, max, nearest', { ...plane, slab: slab('slices', 2, 'max'), interpolation: 'nearest' }],
      ['frame, Å, max', { mode: 'frame', axis: 'c', offset: 0.3, slab: slab('angstrom', 8, 'max') }],
      // cubic reads at the face, no slab
      ['grid at the face, cubic', { mode: 'grid', dimension: { name: 'z', params: 0 } }],
      ['grid, cubic', { mode: 'grid', dimension: { name: 'z', params: 3 } }],
    ];
    for (const [what, props] of cases) {
      const images = [];
      for (const tryUseGpu of [false, true]) {
        const slice = await create(volume, SliceRepresentationProvider, { ...props, tryUseGpu });
        expect(sourceOf(slice)).toBe(tryUseGpu ? 'volume' : 'texels');
        images.push(await imageOf(slice, view));
        slice.destroy();
      }
      const [cpu, gpu] = images;
      const differences = cpu.map((c, i) => Math.abs(c - gpu[i])).sort((a, b) => a - b);
      expect(cpu.filter((c) => c > 0).length, what).toBeGreaterThan(Size * Size * 0.3);
      const near = gpu.map((g, i) => {
        const [x, y] = [i % Size, Math.floor(i / Size)];
        let best = 255;
        for (let dy = -1; dy <= 1; ++dy)
          for (let dx = -1; dx <= 1; ++dx) {
            const [u, v] = [x + dx, y + dy];
            if (u >= 0 && v >= 0 && u < Size && v < Size) best = Math.min(best, Math.abs(g - cpu[v * Size + u]));
          }
        return best;
      });
      // every pixel within a level (8 bits, half floats) of the image's there or next to it: a cell's edge through a
      // pixel's centre falls either side; at most one pixel in a hundred so
      expect.soft(Math.max(...near), `${what}: ${describeDifference(cpu, gpu, near)}`).toBeLessThanOrEqual(1);
      expect.soft(differences.filter((d) => d > 1).length, what).toBeLessThanOrEqual(Size * Size * 0.01);
    }
  });

  it('draws and picks the nearest cell as the image does, at its texels, in frame and plane modes', {
    tags: ['medium'],
  }, async () => {
    const canvas = plugin.canvas3d!;
    // a pick a pixel: not a coarser pick's place, a few Å off
    const { pickScale } = canvas.props;
    canvas.setProps({ pickScale: 1 });
    const volume = createPeakVolume();
    const data = volume.grid.cells.data as Float32Array;
    for (let i = 0; i < data.length; ++i) data[i] = 0.5 + 0.5 * Math.sin(i * 0.37);
    const { space } = volume.grid.cells;
    const toGrid = Mat4.invert(Mat4(), Transform);
    const middle = Vec3.transformMat4(Vec3(), Vec3.create(5.5, 5.5, 5), Transform);
    const halfDiagonal = Vec3.magnitude(Vec3.transformMat4(Vec3(), Vec3.create(N, N, N), Transform)) / 2;
    const view = () =>
      canvas.camera.setState(
        {
          mode: 'orthographic',
          target: middle,
          position: Vec3.scaleAndAdd(Vec3(), middle, Vec3.unitZ, 100),
          up: Vec3.clone(Vec3.unitY),
          radius: 60,
          radiusMax: 400,
        },
        0,
      );
    for (const props of [
      // through the grid points of layer 6 (5.5 is the middle)
      { mode: 'frame', axis: 'c', offset: 5 / halfDiagonal, interpolation: 'nearest' },
      { mode: 'plane', plane: { point: middle, normal: Vec3.create(0.2, -0.1, 1) }, interpolation: 'nearest' },
    ]) {
      const drawn: { pixels: number[]; cells: number[] }[] = [];
      let time = 0;
      let points: { pixel: Vec2; at: Vec3; cell: number }[] = [];
      for (const tryUseGpu of [false, true]) {
        const slice = await create(volume, SliceRepresentationProvider, { ...props, tryUseGpu });
        canvas.add(slice);
        canvas.commit(true);
        // the view fitted to the scene in its first frames, then set: the image and the picks in the same view
        for (let i = 0; i < 3; ++i) {
          canvas.requestDraw();
          canvas.tick((time += 100) as now.Timestamp, { isSynchronous: true });
        }
        view();
        canvas.requestDraw();
        canvas.tick((time += 100) as now.Timestamp, { isSynchronous: true });
        const { data: image } = await plugin.getImageRaw(
          { width: Size, height: Size },
          {
            antialiasing: { name: 'off', params: {} },
          },
        );
        if (!tryUseGpu) {
          // the matrices of the view the image was drawn in
          canvas.camera.update();
          // texels where the box is, their centres well inside a cell: a pick a pixel of 4 × 4 (\`pickScale\`), a few
          // Å off, still in it; their nearest cell
          const values = slice.renderObjects[0].values as ImageValues;
          const q = values.aPosition.ref.value;
          const [width, height] = values.uImageTexDim.ref.value;
          for (let k = 0; k < width * height; ++k) {
            const [u, w] = [((k % width) + 0.5) / width, (Math.floor(k / width) + 0.5) / height];
            const at = Vec3.create(
              ...([0, 1, 2].map((a) => q[a] + u * (q[a + 6] - q[a]) + w * (q[a + 3] - q[a])) as [
                number,
                number,
                number,
              ]),
            );
            const g = Vec3.transformMat4(Vec3(), at, toGrid);
            if ([0, 1, 2].some((a) => g[a] < -0.4 || g[a] > N - 0.6 || Math.abs((g[a] % 1) - 0.5) < 0.3)) continue;
            const window = canvas.camera.project(Vec4(), at);
            const pixel = Vec2.create(Math.floor(window[0]), Math.floor(window[1]));
            if (pixel[0] < 1 || pixel[1] < 1 || pixel[0] >= Size - 1 || pixel[1] >= Size - 1) continue;
            const [x, y, z] = [0, 1, 2].map((a) => Math.round(g[a]));
            points.push({ pixel, at, cell: space.dataOffset(x, y, z) });
          }
          points = points.filter((p, i) => i === 0 || !Vec2.areEqual(p.pixel, points[i - 1].pixel));
        }
        const cells: number[] = [];
        canvas.requestDraw();
        for (const { pixel, at } of points) {
          let hit = canvas.identify(pixel);
          for (let i = 0; i < 50 && hit === 'pending'; ++i) {
            await new Promise((resolve) => setTimeout(resolve, 10));
            hit = canvas.identify(pixel);
          }
          const loci = hit && hit !== 'pending' ? slice.getLoci(hit.id) : undefined;
          cells.push(loci && Volume.Cell.isLoci(loci) ? OrderedSet.getAt(loci.elements[0].indices, 0) : -1);
        }
        drawn.push({ pixels: points.map(({ pixel }) => image[4 * (pixel[1] * Size + pixel[0])]), cells });
        canvas.remove(slice);
        canvas.commit(true);
        slice.destroy();
      }
      const [cpu, gpu] = drawn;
      const what = props.mode;
      expect(points.length, what).toBeGreaterThan(8);
      // the nearest cell's value (the same pixel), and the nearest cell picked
      const differences = cpu.pixels.map((c, i) => Math.abs(c - gpu.pixels[i]));
      expect(Math.max(...differences), what).toBeLessThanOrEqual(1);
      expect(cpu.cells, what).toEqual(points.map((p) => p.cell));
      expect(gpu.cells, what).toEqual(points.map((p) => p.cell));
    }
    canvas.setProps({ pickScale });
  });

  it('cuts by the level whole cells as the image does its texels, nearest or under a slab, and picks so', {
    tags: ['medium'],
  }, async () => {
    const canvas = plugin.canvas3d!;
    const volume = createPeakVolume();
    const data = volume.grid.cells.data as Float32Array;
    for (let i = 0; i < data.length; ++i) data[i] = 0.5 + 0.5 * Math.sin(i * 0.37);
    const middle = Vec3.transformMat4(Vec3(), Vec3.create(5.5, 5.5, 3), Transform);
    const view = () =>
      canvas.camera.setState(
        {
          mode: 'orthographic',
          target: middle,
          position: Vec3.scaleAndAdd(Vec3(), middle, Vec3.unitZ, 100),
          up: Vec3.clone(Vec3.unitY),
          radius: 60,
          radiusMax: 400,
        },
        0,
      );
    // a layer's cells are the image's texels: the two cut the same squares
    const level = { isoValue: Volume.IsoValue.absolute(0.6), mode: 'grid', dimension: { name: 'z', params: 3 } };
    const cases: [string, object][] = [
      ['nearest', { ...level, interpolation: 'nearest' }],
      // a mean nearer the middle
      [
        'a slab',
        {
          ...level,
          isoValue: Volume.IsoValue.absolute(0.5),
          slab: { name: 'slices', params: { radius: 2, aggregation: 'mean' } },
        },
      ],
    ];
    let time = 0;
    for (const [what, props] of cases) {
      const drawn: { image: number[]; cells: number[] }[] = [];
      for (const tryUseGpu of [false, true]) {
        const slice = await create(volume, SliceRepresentationProvider, { ...props, tryUseGpu });
        expect(sourceOf(slice)).toBe(tryUseGpu ? 'volume' : 'texels');
        canvas.add(slice);
        canvas.commit(true);
        // the view fitted to the scene in its first frames, then set: the image and the picks in the same view
        for (let i = 0; i < 3; ++i) {
          canvas.requestDraw();
          canvas.tick((time += 100) as now.Timestamp, { isSynchronous: true });
        }
        view();
        canvas.requestDraw();
        canvas.tick((time += 100) as now.Timestamp, { isSynchronous: true });
        const { data: raw } = await plugin.getImageRaw(
          { width: Size, height: Size },
          {
            antialiasing: { name: 'off', params: {} },
          },
        );
        const image = Array.from({ length: Size * Size }, (_, i) => raw[4 * i]);
        // along the middle row, every 4th pixel
        // the picks in the view the image was drawn in
        canvas.camera.update();
        const cells: number[] = [];
        canvas.requestDraw();
        for (let x = 2; x < Size - 2; x += 4) {
          const pixel = Vec2.create(x, Size / 2);
          let hit = canvas.identify(pixel);
          for (let i = 0; i < 50 && hit === 'pending'; ++i) {
            await new Promise((resolve) => setTimeout(resolve, 10));
            hit = canvas.identify(pixel);
          }
          const loci = hit && hit !== 'pending' ? slice.getLoci(hit.id) : undefined;
          cells.push(loci && Volume.Cell.isLoci(loci) ? OrderedSet.getAt(loci.elements[0].indices, 0) : -1);
        }
        drawn.push({ image, cells });
        canvas.remove(slice);
        canvas.commit(true);
        slice.destroy();
      }
      const [cpu, gpu] = drawn;
      // some drawn, some cut (the view's background too)
      const drawnCount = cpu.image.filter((c) => c > 0).length;
      expect(drawnCount, what).toBeGreaterThan(Size * Size * 0.08);
      expect(drawnCount, what).toBeLessThan(Size * Size * 0.6);
      // every pixel within a level of the image's there or next to it (a cell's edge through a pixel's centre)
      const near = gpu.image.map((g, i) => {
        const [x, y] = [i % Size, Math.floor(i / Size)];
        let best = 255;
        for (let dy = -1; dy <= 1; ++dy)
          for (let dx = -1; dx <= 1; ++dx) {
            const [u, v] = [x + dx, y + dy];
            if (u >= 0 && v >= 0 && u < Size && v < Size) best = Math.min(best, Math.abs(g - cpu.image[v * Size + u]));
          }
        return best;
      });
      expect(Math.max(...near), what).toBeLessThanOrEqual(1);
      expect(cpu.cells.filter((c) => c < 0).length, `${what}: picks cut`).toBeGreaterThan(0);
      // a pick off by its pixel's edge at most
      const off = cpu.cells.filter((c, i) => c !== gpu.cells[i]).length;
      expect(off, `${what}: picks ${cpu.cells} ${gpu.cells}`).toBeLessThanOrEqual(1);
    }
  });
});
