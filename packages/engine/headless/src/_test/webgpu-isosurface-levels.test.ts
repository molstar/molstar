/**
 * Copyright (c) 2026-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { Interval } from '@molstar/core/data/int';
import { Mat4, Tensor, Vec2, Vec3 } from '@molstar/core/math/linear-algebra';
import { Color } from '@molstar/core/util/color';
import { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { HeadlessPluginContext } from '@molstar/engine-headless/context';
import type { LodLevelsValue } from '@molstar/graphics/gl/renderable';
import { IsosurfaceRepresentationProvider } from '@molstar/graphics/repr/volume/isosurface';
import { ColorTheme } from '@molstar/graphics/theme/color';
import { VolumeValueColorTheme, VolumeValueColorThemeParams } from '@molstar/graphics/theme/color/volume-value';
import { SizeTheme } from '@molstar/graphics/theme/size';
import { CustomProperties } from '@molstar/model/model/custom-property';
import { type Grid, Volume } from '@molstar/model/model/volume';
import { getHeldSurfaces } from './particle-target-scene.js';
import { drawSettledView, identifyRead } from './settled-view.js';
import { WebGPU } from './webgpu-module.js';
import { createWebGPUPlugin } from './webgpu-plugin.js';

const Size = 128;
const Dim = [70, 61, 64] as const;

/** An ellipsoid with a hollow, 1 Å a cell; `waves` high ones in it, too short for the coarser levels */
function createVolume(waves = 0): Volume {
  const space = Tensor.Space([...Dim], [2, 1, 0], Float32Array);
  const data = space.create();
  for (let k = 0; k < Dim[2]; k++) {
    for (let j = 0; j < Dim[1]; j++) {
      for (let i = 0; i < Dim[0]; i++) {
        const d = Math.hypot((i - 34) / 28, (j - 30) / 19, (k - 31) / 22);
        const wave = waves * Math.sin(i * 1.3) * Math.cos(j * 1.1);
        space.set(data, i, j, k, 1.5 - d - 0.8 * Math.max(0, 1 - Math.hypot(i - 34, j - 46, k - 31) / 10) + wave);
      }
    }
  }
  return {
    grid: {
      transform: { kind: 'matrix', matrix: Mat4.identity() },
      cells: Tensor.create(space, data),
      stats: { min: -1, max: 1.5, mean: 0, sigma: 0.5 },
    } satisfies Grid,
    instances: [{ transform: Mat4.identity() }],
    sourceData: { kind: 'test', name: 'test', data: {} } as never,
    customProperties: new CustomProperties(),
    _propertyData: Object.create(null),
    _localPropertyData: Object.create(null),
  };
}

/** red and blue halves, by the cells */
const Halves: ColorTheme<any> = {
  factory: () => Halves,
  granularity: 'group',
  color: (location) => {
    const { volume, cell } = location as Volume.Cell.Location;
    return volume.grid.cells.space.getCoords(cell, [0, 0, 0])[0] < 34 ? Color(0xff0000) : Color(0x0000ff);
  },
  props: {},
};

const ctx = {
  colorThemeRegistry: ColorTheme.createRegistry(),
  sizeThemeRegistry: SizeTheme.createRegistry(),
} as never;

/** of an image: the pixels not of the white background, and the sums of what they lack of each channel */
function measure(image: number[]) {
  let covered = 0;
  const lack = [0, 0, 0];
  for (let i = 0; i < image.length; i += 4) {
    if (Math.min(image[i], image[i + 1], image[i + 2]) < 250) covered += 1;
    for (let c = 0; c < 3; ++c) lack[c] += 255 - image[i + c];
  }
  return { covered, lack };
}

describe.skipIf(!WebGPU.module)('levels of an isosurface alone on WebGPU', () => {
  let plugin: HeadlessPluginContext;

  beforeAll(async () => {
    if (!WebGPU.module) return;
    plugin = await createWebGPUPlugin(undefined, { width: Size, height: Size });
    const canvas = plugin.canvas3d!;
    canvas.setProps({
      camera: { ...canvas.props.camera, mode: 'orthographic', manualReset: true },
      renderer: { ...canvas.props.renderer, backgroundColor: 0xffffff as never },
      cameraFog: { name: 'off', params: {} },
    });
  });
  afterAll(() => plugin?.dispose());

  async function createScene(props: object, color = Halves, volume = createVolume()) {
    const canvas = plugin.canvas3d!;
    const { graphics } = canvas;
    const held = await getHeldSurfaces(plugin);
    const repr = IsosurfaceRepresentationProvider.factory(ctx, IsosurfaceRepresentationProvider.getParams);
    repr.setGraphics?.(graphics);
    repr.setTheme({ color, size: SizeTheme.Empty });
    const all = {
      ...PD.getDefaultValues(IsosurfaceRepresentationProvider.getParams(ctx, volume)),
      isoValue: Volume.IsoValue.absolute(0.5),
      ...props,
    };
    await repr.createOrUpdate(all as never, volume).run();
    canvas.add(repr);
    /** the camera along z, x to the right, a pixel `pixel` Å */
    const look = (pixel: number) => {
      const target = Vec3.create(34, 30, 31);
      const at = (distance: number) => {
        canvas.camera.setState({
          target,
          position: Vec3.add(Vec3(), target, Vec3.create(0, 0, distance)),
          up: Vec3.create(0, 1, 0),
          radius: 60,
          radiusMax: 60,
        });
        canvas.camera.update();
        return canvas.camera.getPixelSize(target);
      };
      expect(at((400 * pixel) / at(400))).toBeCloseTo(pixel, 3);
    };
    return {
      look,
      volume,
      repr,
      update: (props: object) => repr.createOrUpdate(props as never).run(),
      ranges: () =>
        repr.renderObjects.map(
          (o) => (o.values as { lodLevels: { ref: { value: LodLevelsValue } } }).lodLevels.ref.value[0],
        ),
      /** the canvas' picture, a pixel `pixel` Å */
      async draw(pixel: number) {
        look(pixel);
        await drawSettledView(canvas);
        const { drawTarget } = plugin.renderer.canvas3dContext!.passes.draw;
        return Array.from(await graphics.readRenderTarget(drawTarget, 0, 0, Size, Size));
      },
      async close() {
        canvas.remove(repr);
        canvas.commit(true);
        repr.destroy();
        expect(await getHeldSurfaces(plugin), 'surfaces left').toBe(held);
      },
    };
  }

  for (const [name, props, type, tags] of [
    ['by kernels', {}, 'texture-mesh', []],
    ['on the CPU', { tryUseGpu: false }, 'mesh', ['medium']],
  ] as const) {
    it(`cover as much as every cell's, each drawn alone in its range: ${name}`, { tags: [...tags] }, async () => {
      const scene = await createScene(props);
      try {
        const pixels = [0.8, 1.7, 3.4];
        const fine: number[][] = [];
        for (const pixel of pixels) fine.push(await scene.draw(pixel));
        await scene.update({ lodTolerance: 1 });
        const { renderObjects } = scene.repr;
        expect(renderObjects.length).toBeGreaterThan(3);
        expect(renderObjects.map((o) => o.type)).toEqual(renderObjects.map(() => type));
        for (const [i, pixel] of pixels.entries()) {
          const image = await scene.draw(pixel);
          const drawn = measure(image);
          const expected = measure(fine[i]);
          expect(expected.covered).toBeGreaterThan(100);
          expect(Math.abs(drawn.covered / expected.covered - 1), `${pixel}`).toBeLessThan(0.06);
          // as red on one side and as blue on the other
          for (const c of [0, 2])
            expect(Math.abs(drawn.lack[c] / expected.lack[c] - 1), `${pixel} ${c}`).toBeLessThan(0.1);

          // that level alone: nothing is left of the picture without it, all of it with nothing else
          const level = scene.ranges().findIndex(([start, end]) => pixel >= start && pixel < end);
          expect(level).toBe(i);
          renderObjects[level].state.visible = false;
          expect(measure(await scene.draw(pixel)).covered).toBe(0);
          renderObjects.forEach((o, j) => (o.state.visible = j === level));
          expect(await scene.draw(pixel)).toEqual(image);
          renderObjects.forEach((o) => (o.state.visible = true));
        }
      } finally {
        await scene.close();
      }
    });
  }

  it('leave no gap between them, nor in a frame as they change', { tags: ['medium'] }, async () => {
    const scene = await createScene({ lodTolerance: 1 });
    try {
      const area: number[] = [];
      for (let pixel = 0.7; pixel < 5; pixel *= 1.09) area.push(measure(await scene.draw(pixel)).covered * pixel ** 2);
      for (const a of area) expect(Math.abs(a / area[0] - 1)).toBeLessThan(0.12);

      // every frame while an iso value makes all of them again, and as they are turned off and on
      const { covered } = measure(await scene.draw(1.7));
      for (const props of [{ isoValue: Volume.IsoValue.absolute(0.55) }, { lodTolerance: 0 }, { lodTolerance: 2 }]) {
        let done = false;
        const task = scene.update(props).then(() => (done = true));
        let frames = 0;
        while (!done || frames === 0) {
          expect(measure(await scene.draw(1.7)).covered).toBeGreaterThan(0.85 * covered);
          frames += 1;
        }
        await task;
        expect(measure(await scene.draw(1.7)).covered).toBeGreaterThan(0.85 * covered);
      }
    } finally {
      await scene.close();
    }
  });

  it.each([
    ['', 0.8],
    [', zoomed in from a coarser level meanwhile', 3.4],
  ])('are drawn in every frame while an update gives them other programs%s', { tags: ['medium'] }, async (_, from) => {
    const scene = await createScene({ lodTolerance: 1, tryUseGpu: false });
    try {
      const canvas = plugin.canvas3d!;
      const { drawTarget } = plugin.renderer.canvas3dContext!.passes.draw;
      const near = measure(await scene.draw(0.8)).covered;
      let { covered } = measure(await scene.draw(from));
      const { drawCount } = scene.repr.renderObjects[0].values as { drawCount: { ref: { version: number } } };
      const { version } = drawCount.ref;
      let isDone = false;
      // (as often as it can it lets frames be drawn: the finest level is made, the others are not)
      const task = scene.repr
        .createOrUpdate({ isoValue: Volume.IsoValue.absolute(0.52), celShaded: true } as never)
        .run(() => {}, 1)
        .then(() => (isDone = true));
      let meanwhile = 0;
      let time = now() + 1e6;
      for (let after = 0; after < 30; after += +isDone) {
        if (!isDone && drawCount.ref.version !== version && ++meanwhile === 1) {
          scene.look(0.8);
          covered = near;
        }
        canvas.requestDraw();
        canvas.tick((time += 16) as now.Timestamp);
        const image = Array.from(await canvas.graphics.readRenderTarget(drawTarget, 0, 0, Size, Size));
        expect(measure(image).covered, `frames meanwhile ${meanwhile}, after ${after}`).toBeGreaterThan(0.5 * covered);
        await new Promise((resolve) => setTimeout(resolve, 2));
      }
      await task;
      expect(meanwhile).toBeGreaterThan(0);
    } finally {
      await scene.close();
    }
  });

  it('are drawn from any distance after an iso value made them larger', { tags: ['medium'] }, async () => {
    const canvas = plugin.canvas3d!;
    const { camera } = canvas.props;
    canvas.setProps({ camera: { ...camera, mode: 'perspective' } });
    const volume = createVolume();
    const scene = await createScene(
      { lodTolerance: 1, tryUseGpu: false, isoValue: Volume.IsoValue.absolute(1.3) },
      Halves,
      volume,
    );
    try {
      await scene.update({ isoValue: Volume.IsoValue.absolute(0.5) });
      // (around where each level takes over: by the bounds of the first surface none was drawn)
      let last = Infinity;
      for (let pixel = 0.5; pixel < 5; pixel *= 1.05) {
        const { covered } = measure(await scene.draw(pixel));
        expect(covered, `${pixel}`).toBeGreaterThan(0.75 * Math.min(last, 1e4));
        last = covered;
      }
    } finally {
      await scene.close();
      canvas.setProps({ camera });
    }
  });

  it('are drawn in every frame while an iso value makes them smaller', { tags: ['medium'] }, async () => {
    const canvas = plugin.canvas3d!;
    const { camera } = canvas.props;
    canvas.setProps({ camera: { ...camera, mode: 'perspective' } });
    const scene = await createScene({ lodTolerance: 1, tryUseGpu: false });
    const { drawTarget } = plugin.renderer.canvas3dContext!.passes.draw;
    const [large, small] = [0.5, 1.1].map((v) => Volume.IsoValue.absolute(v));
    let time = now() + 2e6;
    let frames = 0;
    try {
      // (where the second level takes over by the bounds of the one surface or the other)
      for (let pixel = 1.2; pixel < 1.42; pixel += 0.02) {
        await scene.update({ isoValue: large });
        // (the surfaces before are drawn till the update ends)
        const { covered } = measure(await scene.draw(pixel));
        let isDone = false;
        const task = scene.repr
          .createOrUpdate({ isoValue: small } as never)
          .run(() => {}, 1)
          .then(() => (isDone = true));
        while (!isDone) {
          canvas.requestDraw();
          canvas.tick((time += 16) as now.Timestamp);
          const image = Array.from(await canvas.graphics.readRenderTarget(drawTarget, 0, 0, Size, Size));
          expect(measure(image).covered, `${pixel}, frame ${frames}`).toBeGreaterThan(0.9 * covered);
          frames += 1;
          await new Promise((resolve) => setTimeout(resolve, 1));
        }
        await task;
      }
      expect(frames).toBeGreaterThan(20);
    } finally {
      await scene.close();
      canvas.setProps({ camera });
    }
  });

  it('are of the color of the surface by its value, not of what is beside it', { tags: ['medium'] }, async () => {
    // red at the iso value, green a quarter of a cell below it and blue above: all of the full surface is red
    const colors = [0x00ff00, 0x00ff00, 0xff0000, 0xff0000, 0x0000ff, 0x0000ff].map(
      (c, i) => [Color(c), [0, 0.585, 0.595, 0.605, 0.615, 1][i]] as [Color, number],
    );
    const params = {
      ...PD.getDefaultValues(VolumeValueColorThemeParams),
      colorList: { kind: 'interpolate' as const, colors },
    };
    const volume = createVolume(0.1);
    const scene = await createScene({ lodTolerance: 1 }, VolumeValueColorTheme({ volume }, params), volume);
    try {
      for (const pixel of [0.8, 1.7, 3.4]) {
        const { covered, lack } = measure(await scene.draw(pixel));
        expect(covered).toBeGreaterThan(100);
        // (of 255 a pixel: red lacks none but by its shade, green and blue all)
        expect(Math.min(lack[1], lack[2]) - lack[0], `${pixel}`).toBeGreaterThan(0.6 * 255 * covered);
        expect(Math.abs(lack[1] / lack[2] - 1), `${pixel}`).toBeLessThan(0.02);
      }
    } finally {
      await scene.close();
    }
  });

  it("pick the volume's cells where they are", { tags: ['medium'] }, async () => {
    const scene = await createScene({ lodTolerance: 1 });
    try {
      const canvas = plugin.canvas3d!;
      for (const [pixel, cell] of [
        [0.8, 1],
        [1.7, 2],
      ]) {
        await scene.draw(pixel);
        for (const [x, y] of [
          [0, 0],
          [-15, 4],
          [14, -6],
        ]) {
          const at = Vec2.create(Size / 2 + x / pixel, Size / 2 - y / pixel);
          const hit = await identifyRead(canvas, at);
          const loci = hit && canvas.getLoci(hit.id).loci;
          expect(loci && Volume.Cell.isLoci(loci), `${pixel} ${x} ${y}`).toBe(true);
          const index = Interval.start((loci as Volume.Cell.Loci).elements[0].indices as Interval);
          const coords = scene.volume.grid.cells.space.getCoords(index as Volume.CellIndex, [0, 0, 0]);
          // (within a triangle of the level's, a cell of it beside the pixel, and half a pixel)
          expect(Math.abs(coords[0] - 34 - x)).toBeLessThanOrEqual(2 * cell + 1);
          expect(Math.abs(coords[1] - 30 - y)).toBeLessThanOrEqual(2 * cell + 1);
          // of the side towards the camera
          expect(coords[2]).toBeGreaterThan(31);
        }
      }
    } finally {
      await scene.close();
    }
  });
});
