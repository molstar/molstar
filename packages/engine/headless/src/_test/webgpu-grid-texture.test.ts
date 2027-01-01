/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it, vi } from 'vitest';
import { Mat4, Tensor, Vec3 } from '@molstar/core/math/linear-algebra';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { WebGPUContext } from '@molstar/graphics/gl/webgpu/context';
import { DirectVolumeRepresentationProvider } from '@molstar/graphics/repr/volume/direct-volume';
import type { VolumeRepresentation } from '@molstar/graphics/repr/volume/representation';
import { CustomProperties } from '@molstar/model/model/custom-property';
import type { Volume } from '@molstar/model/model/volume';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { ParseCube, VolumeFromCube } from '@molstar/engine/state/formats/volume/cube';
import { RawData } from '@molstar/engine/state/transforms/data/fetch';
import { VolumeRepresentation3D } from '@molstar/engine/state/transforms/volume/representation';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

const Size = 64;

/** A grid of more cells than are written to its texture at once, a cube of ones in its last layers */
const Dim = Vec3.create(128, 128, 96);
const Middle = Vec3.create(40, 90, 84);
function createVolume(): Volume {
  const space = Tensor.Space([...Dim], [2, 1, 0], Float32Array);
  const data = space.create();
  for (let z = -4; z <= 4; ++z)
    for (let y = -4; y <= 4; ++y)
      for (let x = -4; x <= 4; ++x) space.set(data, Middle[0] + x, Middle[1] + y, Middle[2] + z, 1);
  return {
    grid: {
      transform: { kind: 'matrix', matrix: Mat4.identity() },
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

/** A cube file of 8³ points, its values rising to the middle */
function createCube() {
  const n = 8;
  const lines = [
    'cube',
    'test',
    '1 0 0 0',
    ...[0, 1, 2].map((a) => `${n} ${[0, 1, 2].map((b) => (a === b ? 1 : 0)).join(' ')}`),
  ];
  lines.push('1 0 0 0 0');
  for (let x = 0; x < n; ++x) {
    for (let y = 0; y < n; ++y) {
      const row: string[] = [];
      for (let z = 0; z < n; ++z) row.push(Math.exp(-Math.hypot(x - 3.5, y - 3.5, z - 3.5)).toFixed(5));
      for (let i = 0; i < n; i += 6) lines.push(row.slice(i, i + 6).join(' '));
    }
  }
  return `${lines.join('\n')}\n`;
}

const controlPoints = [
  [0.5, 0],
  [0.6, 1],
] as never;

describe.skipIf(!WebGPU.module)("a grid's shared texture on WebGPU", () => {
  it('is written in layers where they are, once for two direct volumes', { tags: ['medium'] }, async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
    try {
      await plugin.init();
      const canvas = plugin.canvas3d!;
      canvas.setProps({ renderer: { ...canvas.props.renderer, backgroundColor: Color(0x000000) } });
      plugin.renderer.imagePass.setProps({ renderer: canvas.props.renderer });
      const { graphics } = canvas;
      const ctx = { graphics, ...plugin.representation.volume.themes };
      const volume = createVolume();
      const provider = DirectVolumeRepresentationProvider;
      const create = async () => {
        const repr = provider.factory(ctx as never, provider.getParams as never) as VolumeRepresentation<never>;
        // (the cells as written, no coarser levels of them)
        const params = PD.getDefaultValues(provider.getParams(ctx as never, volume));
        const props = { ...params, controlPoints, lodTolerance: 0 };
        await repr.createOrUpdate(props as never, volume).run();
        return repr;
      };
      // the grids' textures held
      const made = vi.spyOn(graphics.resources, 'texture');
      const count = () =>
        made.mock.calls.filter(([kind], i) => kind === 'volume-uint8' && made.mock.results[i].value.getByteCount() > 0)
          .length;
      // the grid's, and the placeholder the first is drawn by till it is filled
      const a = await create();
      await graphics.resources.pending.whenReady();
      expect(count()).toBe(2);
      const b = await create();
      expect(count()).toBe(2);
      a.destroy();
      expect(count()).toBe(1);

      canvas.add(b);
      canvas.commit(true);
      const target = Vec3.addScalar(Vec3(), Middle, 0);
      for (const [direction, up] of [
        [Vec3.unitZ, Vec3.unitY],
        [Vec3.unitX, Vec3.unitY],
      ]) {
        canvas.camera.setState(
          {
            mode: 'orthographic',
            target,
            position: Vec3.scaleAndAdd(Vec3(), target, direction, 100),
            up: Vec3.clone(up),
            radius: 30,
            radiusMax: 400,
          },
          0,
        );
        const { data } = await plugin.getImageRaw({ width: Size, height: Size });
        let sum = 0;
        let x = 0;
        let y = 0;
        for (let i = 0; i < Size * Size; ++i) {
          const w = data[4 * i] + data[4 * i + 1] + data[4 * i + 2] > 60 ? 1 : 0;
          sum += w;
          x += w * ((i % Size) + 0.5);
          y += w * (Math.floor(i / Size) + 0.5);
        }
        expect(sum).toBeGreaterThan(20);
        expect(Math.abs(x / sum - Size / 2)).toBeLessThan(1);
        expect(Math.abs(y / sum - Size / 2)).toBeLessThan(1);
      }
      expect((graphics as WebGPUContext).takeErrors?.() ?? []).toEqual([]);
      canvas.remove(b);
      canvas.commit(true);
      b.destroy();
      expect(count()).toBe(0);
    } finally {
      plugin.dispose();
    }
  });

  // a direct volume and a slice drawn from the texture
  for (const type of ['direct-volume', 'slice'])
    it(`is filled again after the context is restored, the image the same: ${type}`, { tags: ['medium'] }, async () => {
      // its context released and restored: one of its own, not the worker's shared one
      const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size }, { own: true });
      try {
        await plugin.init();
        await plugin
          .build()
          .toRoot()
          .apply(RawData, { data: createCube(), label: 'cube' })
          .apply(ParseCube)
          .apply(VolumeFromCube)
          .apply(VolumeRepresentation3D, {
            type: { name: type, params: type === 'slice' ? { dimension: { name: 'z', params: 3 } } : {} },
            colorTheme: { name: 'volume-value', params: {} },
            sizeTheme: { name: 'uniform', params: {} },
          } as never)
          .commit();
        const image = await plugin.getImageRaw({ width: Size, height: Size });
        expect(new Set(image.data).size).toBeGreaterThan(2);
        const graphics = plugin.canvas3d!.graphics;
        const camera = plugin.canvas3d!.camera.getSnapshot();

        const context = plugin.renderer.canvas3dContext!;
        const lost = new Promise<void>((resolve) => context.contextLost!.subscribe(() => resolve()));
        expect(context.release!()).toBe(true);
        await lost;
        expect(await context.restore!()).toBe(true);
        const restored = plugin.canvas3d!.graphics as WebGPUContext;
        expect(restored).not.toBe(graphics);
        // the view is fitted again with the context, once the volume is in the scene
        await plugin.getImageRaw({ width: Size, height: Size });
        plugin.canvas3d!.camera.setState(camera, 0);
        const again = await plugin.getImageRaw({ width: Size, height: Size });
        expect(again.data).toEqual(image.data);
        expect(restored.takeErrors?.() ?? []).toEqual([]);
      } finally {
        plugin.dispose();
      }
    });
});
