/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { Vec2, Vec3 } from '@molstar/core/math/linear-algebra';
import { Color } from '@molstar/core/util/color';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import type { HeadlessPluginContext } from '@molstar/engine-headless/context';
import {
  compareImages,
  createDirectVolumeScene,
  createLayeredBall,
  createNoise,
  createSmoothBall,
  createTestVolume,
  getMeanSample,
  OpacityProps,
  watchLevelTextures,
} from './direct-volume-scene.js';
import { drawSettledView } from './settled-view.js';
import { WebGPU } from './webgpu-module.js';
import { createWebGPUPlugin } from './webgpu-plugin.js';

const Size = 64;
/** shares of the picture's height: several cells a pixel, and several pixels a cell */
const Small = 0.35;
const Large = 30;

describe.skipIf(!WebGPU.module)('levels of a direct volume on WebGPU', () => {
  let plugin: HeadlessPluginContext;

  beforeAll(async () => {
    if (!WebGPU.module) return;
    plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
    await plugin.init();
    // what the levels do to a picture, not its upsampling
    plugin.renderer.imagePass.setProps({ volumeResolutionScale: 1 });
  });
  afterAll(() => plugin?.dispose());

  it('are each as opaque as the grid, of any size', async () => {
    const textures = watchLevelTextures(plugin.canvas3d!.graphics);
    // (sizes odd at the first level, the second or none)
    const volume = createNoise(Vec3.create(66, 48, 41));
    const scene = await createDirectVolumeScene(plugin, volume);
    try {
      scene.look(Small);
      await scene.draw(Size);
      const expected = getMeanSample(volume, scene.getValues().tTransferTex.ref.value.array);
      // (the texture's chain goes on to one cell, the ray marcher does not)
      const levels = (await textures.readMeans()).slice(0, scene.getLevelCount());
      expect(levels.map((l) => l.size)).toEqual([
        [34, 24, 22],
        [17, 12, 11],
      ]);
      for (const { mean } of levels) {
        expect(Math.abs(mean[0] / expected.opacity - 1)).toBeLessThan(0.02);
        expect(Math.abs(mean[1] / expected.value - 1)).toBeLessThan(0.02);
      }
    } finally {
      textures.unwatch();
      scene.close();
    }
  });

  it('seen small is as the full picture averaged', { tags: ['medium'] }, async () => {
    // the peaks of noise alone: what rays of coarse pixels hit now and then
    const peaks = { ...OpacityProps, alpha: 1, controlPoints: [Vec2.create(0.55, 0), Vec2.create(0.7, 0.5)] };
    for (const [name, volume, props] of [
      ['noise', createNoise(Vec3.create(96, 96, 96)), peaks],
      ['smooth', createSmoothBall(96), OpacityProps],
    ] as const) {
      const scene = await createDirectVolumeScene(plugin, volume, props);
      try {
        for (const share of [0.35, 0.15]) {
          scene.look(share);
          await scene.update({ lodTolerance: 0 });
          const full = await scene.draw(Size, 16);
          const without = compareImages(await scene.draw(Size), full);
          await scene.update({ lodTolerance: 1 });
          const withLevels = compareImages(await scene.draw(Size), full);
          expect(withLevels.expectedMean, name).toBeGreaterThan(20);
          expect(scene.isDrawnByLevels()).toBe(true);
          expect(Math.abs(withLevels.mean / withLevels.expectedMean - 1), `${name} ${share}`).toBeLessThan(0.06);
          // (nothing to miss in the smooth one)
          const limit = name === 'noise' ? 0.8 * without.difference : 1.5;
          expect(withLevels.difference, `${name} ${share}`).toBeLessThan(limit);
        }
      } finally {
        scene.close();
      }
    }
  });

  it('has the colors of what shows, not of what is hidden beside it', async () => {
    // waves between 0.25 and 0.75, and peaks around those alone: by its mean value, 0.5, a level's color would be that in
    // between, which nothing that shows has
    const peaks = [0.1, 0.25, 0.4, 0.6, 0.75, 0.9].map((v) => Vec2.create(v, v === 0.25 || v === 0.75 ? 0.6 : 0));
    const colors = [Color(0xff0000), Color(0x00ff00), Color(0x0000ff)];
    const volume = createTestVolume(Vec3.create(64, 64, 64), (x, y, z) => {
      return 0.5 + 0.25 * Math.sin((x + y) * 0.8) * Math.sign(Math.sin((z + 0.5) * 0.8));
    });
    for (const controlPoints of [peaks, peaks.slice(0, 3)]) {
      const scene = await createDirectVolumeScene(plugin, volume, { ...OpacityProps, controlPoints }, colors);
      try {
        scene.look(Small);
        for (const channel of [0, 1, 2]) {
          await scene.update({ lodTolerance: 0 });
          const full = await scene.draw(Size, 16, channel);
          await scene.update({ lodTolerance: 1 });
          const { mean, expectedMean } = compareImages(await scene.draw(Size, 1, channel), full);
          expect(Math.abs((mean || 0) - (expectedMean || 0)), `${controlPoints.length} ${channel}`).toBeLessThan(6);
        }
        expect(scene.isDrawnByLevels()).toBe(true);
      } finally {
        scene.close();
      }
    }
  });

  it('has them where samples are blended in linear light', { tags: ['medium'] }, async () => {
    const canvas = plugin.canvas3d!;
    const controlPoints = [0.1, 0.25, 0.4].map((v) => Vec2.create(v, v === 0.25 ? 0.6 : 0));
    const colors = [Color(0xc04040), Color(0x40a040), Color(0x4060c0)];
    const volume = createTestVolume(Vec3.create(64, 64, 64), (x, y, z) => {
      return 0.5 + 0.25 * Math.sin((x + y) * 0.8) * Math.sign(Math.sin((z + 0.5) * 0.8));
    });
    /** the light of an image, a mean a channel */
    const getLight = async (scale: number) => {
      const size = { width: Size * scale, height: Size * scale };
      const { data } = await plugin.getImageRaw(size, { antialiasing: { name: 'off', params: {} } });
      const light = [0, 0, 0];
      for (let i = 0; i < data.length; i += 4) {
        const color = Color.toVec3Linear(Vec3(), Color.fromRgb(data[i], data[i + 1], data[i + 2]));
        for (let c = 0; c < 3; ++c) light[c] += color[c] / (data.length / 4);
      }
      return light;
    };
    canvas.setProps({ renderer: { ...canvas.props.renderer, colorSpace: 'linear' } });
    const scene = await createDirectVolumeScene(plugin, volume, { ...OpacityProps, controlPoints }, colors);
    try {
      scene.look(Small);
      await scene.update({ lodTolerance: 0 });
      const full = await getLight(16);
      await scene.update({ lodTolerance: 1 });
      const levels = await getLight(1);
      expect(scene.isDrawnByLevels()).toBe(true);
      // (in display light green is half of red, decoded a quarter)
      expect(full[1] / full[0]).toBeLessThan(0.35);
      for (let c = 0; c < 3; ++c) expect(Math.abs(levels[c] / full[c] - 1), `${c}`).toBeLessThan(0.1);
    } finally {
      scene.close();
      canvas.setProps({ renderer: { ...canvas.props.renderer, colorSpace: 'display' } });
    }
  });

  it('of an odd size loses no slice', { tags: ['medium'] }, async () => {
    // halved from odd sizes (150, 75, 37, 18) the last level would skip the middle
    const n = 300;
    const scene = await createDirectVolumeScene(
      plugin,
      createTestVolume(Vec3.create(n, n, n), (_x, _y, z) => (z >= 148 && z < 152 ? 0.9 : 0)),
      { ...OpacityProps, alpha: 1 },
    );
    try {
      scene.look(n / 16 / Size, Vec3.create(0.1, 0.1, 1));
      await scene.update({ lodTolerance: 0 });
      const full = await scene.draw(Size, 16);
      await scene.update({ lodTolerance: 1 });
      const { mean, expectedMean } = compareImages(await scene.draw(Size), full);
      expect(expectedMean).toBeGreaterThan(50);
      expect(mean / expectedMean).toBeGreaterThan(0.6);
      expect(scene.isDrawnByLevels()).toBe(true);
    } finally {
      scene.close();
    }
  });

  it('of a thin one is as even as the grid', { tags: ['medium'] }, async () => {
    // a step of the cells a pixel covers goes past it: rays would hit or miss by their jitter
    const volume = createTestVolume(Vec3.create(256, 256, 4), () => 0.5);
    const scene = await createDirectVolumeScene(plugin, volume, { ...OpacityProps, alpha: 0.5 });
    try {
      scene.look(256 / 16 / Size);
      await scene.update({ lodTolerance: 0 });
      const full = await scene.draw(Size, 16);
      const without = compareImages(await scene.draw(Size), full);
      await scene.update({ lodTolerance: 1 });
      const withLevels = compareImages(await scene.draw(Size), full);
      expect(withLevels.expectedMean).toBeGreaterThan(20);
      expect(Math.abs(withLevels.mean / withLevels.expectedMean - 1)).toBeLessThan(0.15);
      expect(withLevels.difference).toBeLessThan(1.3 * without.difference + 2);
      expect(scene.isDrawnByLevels()).toBe(true);
    } finally {
      scene.close();
    }
  });

  it('is as bright as the grid by a light from any side', { tags: ['medium'] }, async () => {
    const canvas = plugin.canvas3d!;
    const { light, ambientIntensity } = canvas.props.renderer;
    const controlPoints = [Vec2.create(0.4, 0), Vec2.create(0.6, 0.5)];
    const volume = createNoise(Vec3.create(96, 96, 96));
    const scene = await createDirectVolumeScene(plugin, volume, {
      ...OpacityProps,
      alpha: 0.5,
      ignoreLight: false,
      controlPoints,
    });
    try {
      scene.look(Small);
      for (const inclination of [180, 120, 60]) {
        const lights = [{ ...light[0], inclination, azimuth: 0, intensity: 0.9 }];
        canvas.setProps({ renderer: { ...canvas.props.renderer, ambientIntensity: 0.1, light: lights } });
        await scene.update({ lodTolerance: 0 });
        const full = await scene.draw(Size, 16);
        await scene.update({ lodTolerance: 1 });
        const { mean, expectedMean } = compareImages(await scene.draw(Size), full);
        expect(Math.abs(mean / expectedMean - 1), `light from ${inclination}`).toBeLessThan(0.2);
      }
      expect(scene.isDrawnByLevels()).toBe(true);
    } finally {
      canvas.setProps({ renderer: { ...canvas.props.renderer, light, ambientIntensity } });
      scene.close();
    }
  });

  it('seen large is drawn as without levels', { tags: ['medium'] }, async () => {
    const scene = await createDirectVolumeScene(plugin, createSmoothBall(64), { ...OpacityProps, ignoreLight: false });
    try {
      scene.look(Large);
      const withLevels = await scene.draw(Size);
      await scene.update({ lodTolerance: 0 });
      expect(withLevels).toEqual(await scene.draw(Size));
      // drawn by the levels' program once too
      await scene.update({ lodTolerance: 1 });
      scene.look(Small);
      await scene.draw(Size);
      scene.look(Large);
      expect(await scene.draw(Size)).toEqual(withLevels);
    } finally {
      scene.close();
    }
  });

  it('are made again for another transfer function, and let go with the volume', { tags: ['medium'] }, async () => {
    const { stats } = plugin.canvas3d!.graphics;
    const controlPoints = [Vec2.create(0.3, 0), Vec2.create(0.5, 0.4), Vec2.create(0.7, 0)];
    const volume = createLayeredBall(64);
    const draw = async (renderMode: 'composite' | 'additive' | 'maximum', isChanged: boolean) => {
      const props = { ...OpacityProps, renderMode };
      const scene = await createDirectVolumeScene(plugin, volume, isChanged ? props : { ...props, controlPoints });
      try {
        scene.look(Small);
        if (isChanged) {
          await scene.draw(Size);
          await scene.update({ controlPoints });
        }
        return await scene.draw(Size);
      } finally {
        scene.close();
      }
    };
    await draw('composite', false);
    const held = stats.resourceCounts.texture;
    for (const mode of ['composite', 'additive', 'maximum'] as const) {
      const image = await draw(mode, true);
      expect(image.some((v) => v > 2)).toBe(true);
      expect(image).toEqual(await draw(mode, false));
    }
    expect(stats.resourceCounts.texture).toBe(held);
  });

  it('of a large one: a placeholder from the first frame, the grid in an image', { tags: ['medium'] }, async () => {
    const canvas = plugin.canvas3d!;
    // its program compiled by another, else the first frame has none to draw it by
    const small = await createDirectVolumeScene(plugin, createSmoothBall(16));
    small.look(0.9);
    await drawSettledView(canvas);
    small.close();

    const volume = createSmoothBall(128);
    const scene = await createDirectVolumeScene(plugin, volume);
    const getDrawn = ({ getValues }: typeof scene) => getValues().uGridTexDim.ref.value[0];
    try {
      scene.look(0.9);
      expect(getDrawn(scene)).toBe(64);
      canvas.commit(true);
      canvas.requestDraw();
      canvas.tick((globalThis.performance.now() + 1000) as never, { isSynchronous: true });
      const image = await canvas.graphics.readRenderTarget(canvas.graphics.createDrawTarget(), 0, 0, Size, Size);
      expect(image[4 * (Size * (Size / 2) + Size / 2)]).toBeGreaterThan(20);

      const drawn = await scene.draw(Size);
      expect(getDrawn(scene)).toBe(128);
      // made without one, the texture there already
      const other = await createDirectVolumeScene(plugin, volume);
      try {
        expect(getDrawn(other)).toBe(128);
        scene.hide();
        other.look(0.9);
        expect(await other.draw(Size)).toEqual(drawn);
      } finally {
        other.close();
      }
    } finally {
      scene.close();
    }
  });

  it('come and go on the canvas as it zooms, the volume in every frame', { tags: ['medium'] }, async () => {
    const canvas = plugin.canvas3d!;
    const textures = watchLevelTextures(canvas.graphics);
    const scene = await createDirectVolumeScene(plugin, createLayeredBall(64));
    const drawTarget = canvas.graphics.createDrawTarget();
    const read = async () => {
      return Array.from(await canvas.graphics.readRenderTarget(drawTarget, 0, 0, Size, Size));
    };
    const settled = async (share: number) => {
      scene.look(share);
      await drawSettledView(canvas);
      return read();
    };
    try {
      const near = await settled(Large);
      // the first frames, the levels' program not compiled yet, show it too
      scene.look(Small);
      for (let i = 0; i < 3; ++i) {
        canvas.requestDraw();
        canvas.tick((globalThis.performance.now() + 1000) as never);
        expect((await read()).some((v, j) => j % 4 === 0 && v > 20)).toBe(true);
      }
      const small = await settled(Small);
      expect(await settled(Large)).toEqual(near);
      expect(await settled(Small)).toEqual(small);
      // made once
      expect(textures.count).toBe(1);
      await scene.update({ lodTolerance: 0 });
      expect(await settled(Small)).not.toEqual(small);
    } finally {
      textures.unwatch();
      scene.close();
    }
  });
});
