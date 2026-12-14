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
      const slice = await create(volume, SliceRepresentationProvider, { dimension: { name, params: Peak[a] } });
      const expected = await middleOf(isosurface, view);
      const at = await middleOf(slice, view);
      isosurface.destroy();
      slice.destroy();
      // half a cell is about 3 pixels
      for (const k of [0, 1]) expect(Math.abs(at[k] - expected[k]), `${name}: ${at} for ${expected}`).toBeLessThan(1);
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
      const slice = await create(volume, SliceRepresentationProvider, props);
      const at = await middleOf(slice, view);
      slice.destroy();
      for (const k of [0, 1]) expect(Math.abs(at[k] + 0.5 - Size / 2), `${props.mode}: ${at}`).toBeLessThan(1);
    }
  });
});
