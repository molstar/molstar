/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { vi } from 'vitest';
import { Mat4, Tensor, Vec2, Vec3 } from '@molstar/core/math/linear-algebra';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { HeadlessPluginContext } from '@molstar/engine-headless/context';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { WebGPUContext } from '@molstar/graphics/gl/contexts/webgpu';
import type { Scene } from '@molstar/graphics/gl/scene';
import { Theme } from '@molstar/graphics/theme/theme';
import type { DirectVolumeValues } from '@molstar/graphics/gl/renderable/direct-volume';
import {
  type DirectVolumeLevelsValues,
  getDirectVolumeLevelCount,
} from '@molstar/graphics/gl/renderable/direct-volume-levels';
import {
  type DirectVolumeProps,
  DirectVolumeRepresentationProvider,
} from '@molstar/graphics/repr/volume/direct-volume';
import { CustomProperties } from '@molstar/model/model/custom-property';
import { Grid, type Volume } from '@molstar/model/model/volume';

/** A volume of `dimensions` cells of 1 Å with `value` (0 to 1) at each */
export function createTestVolume(dimensions: Vec3, value: (x: number, y: number, z: number) => number): Volume {
  const space = Tensor.Space([...dimensions], [2, 1, 0], Float32Array);
  const data = space.create();
  const [nx, ny, nz] = dimensions;
  for (let z = 0; z < nz; ++z) {
    for (let y = 0; y < ny; ++y) for (let x = 0; x < nx; ++x) space.set(data, x, y, z, value(x, y, z));
  }
  return {
    grid: {
      transform: { kind: 'matrix', matrix: Mat4.identity() },
      cells: Tensor.create(space, data),
      stats: { min: 0, max: 1, mean: 0.5, sigma: 0.25 },
    },
    instances: [{ transform: Mat4.identity() }],
    sourceData: { kind: 'test', name: 'test', data: {} } as never,
    customProperties: new CustomProperties(),
    _propertyData: Object.create(null),
    _localPropertyData: Object.create(null),
  };
}

/** A ball whose cells are dense in every third layer alone: what a ray of coarse steps through the grid aliases on */
export function createLayeredBall(n: number) {
  const middle = (n - 1) / 2;
  return createTestVolume(Vec3.create(n, n, n), (x, y, z) => {
    const r = Math.hypot(x - middle, y - middle, z - middle) / middle;
    return r < 0.9 && (x + y + z) % 3 === 0 ? 0.7 : 0;
  });
}

/** A ball as even as its edge is soft, a level of it as the grid */
export function createSmoothBall(n: number) {
  const middle = (n - 1) / 2;
  return createTestVolume(Vec3.create(n, n, n), (x, y, z) => {
    const r = Math.hypot(x - middle, y - middle, z - middle) / middle;
    return 0.8 * Math.exp(-4 * r * r);
  });
}

/** Noise of no order, the same every time */
export function createNoise(dimensions: Vec3) {
  return createTestVolume(dimensions, (x, y, z) => {
    const v = Math.sin(x * 12.9898 + y * 78.233 + z * 37.719) * 43758.5453;
    return 0.2 + 0.6 * (v - Math.floor(v));
  });
}

/** The mean of what the ray marcher reads in `volume`, between its cells: the value, the opacity `table` gives it */
export function getMeanSample({ grid }: Volume, table: ArrayLike<number>) {
  const { space, data } = grid.cells;
  const size = space.dimensions as Vec3;
  const sum = { opacity: 0, value: 0 };
  const n = 200_000;
  // (an even spread of points: the additive recurrence of the plastic number)
  const Steps = [0.8191725133961645, 0.6710436067037893, 0.5497004779019703];
  const cell = [0, 0, 0];
  const part = [0, 0, 0];
  for (let i = 0; i < n; ++i) {
    for (let a = 0; a < 3; ++a) {
      const p = ((0.5 + (i + 1) * Steps[a]) % 1) * size[a] - 0.5;
      cell[a] = Math.floor(p);
      part[a] = p - cell[a];
    }
    let value = 0;
    for (let c = 0; c < 8; ++c) {
      let weight = 1;
      const at = [0, 0, 0];
      for (let a = 0; a < 3; ++a) {
        const b = (c >> a) & 1;
        weight *= b ? part[a] : 1 - part[a];
        at[a] = Math.min(size[a] - 1, Math.max(0, cell[a] + b));
      }
      value += weight * space.get(data, at[0], at[1], at[2]);
    }
    const t = value * 255;
    const j = Math.min(254, Math.floor(t));
    sum.value += value / n;
    sum.opacity += (table[j] + (table[j + 1] - table[j]) * (t - j)) / 255 / n;
  }
  return sum;
}

function halfToNumber(h: number) {
  const exponent = (h >> 10) & 31;
  const fraction = h & 1023;
  const value = exponent === 0 ? fraction * 2 ** -24 : 2 ** (exponent - 15) * (1 + fraction / 1024);
  return h & 0x8000 ? -value : value;
}

/** The levels `graphics` makes from now on, by their textures */
export function watchLevelTextures(graphics: GraphicsContext) {
  const { device } = graphics as unknown as WebGPUContext;
  const textures: GPUTexture[] = [];
  const create = device.createTexture.bind(device);
  const spy = vi.spyOn(device, 'createTexture').mockImplementation((d) => {
    const texture = create(d);
    if (d.dimension === '3d' && d.format === 'rgba16float' && texture.mipLevelCount > 1) textures.push(texture);
    return texture;
  });
  return {
    get count() {
      return textures.length;
    },
    unwatch: () => spy.mockRestore(),
    /** per level of the last one: its size, the means of its channels */
    async readMeans() {
      const texture = textures[textures.length - 1];
      const levels: { size: number[]; mean: number[] }[] = [];
      for (let level = 0; level < texture.mipLevelCount; ++level) {
        const size = [texture.width, texture.height, texture.depthOrArrayLayers].map((n) => Math.max(1, n >> level));
        const bytesPerRow = Math.ceil((size[0] * 8) / 256) * 256;
        const buffer = device.createBuffer({
          size: bytesPerRow * size[1] * size[2],
          // COPY_DST, MAP_READ
          usage: 8 | 1,
        });
        const encoder = device.createCommandEncoder();
        encoder.copyTextureToBuffer(
          { texture, mipLevel: level },
          { buffer, bytesPerRow, rowsPerImage: size[1] },
          size as [number, number, number],
        );
        device.queue.submit([encoder.finish()]);
        await buffer.mapAsync(1);
        const data = new Uint16Array(buffer.getMappedRange());
        const mean = [0, 0, 0, 0];
        for (let row = 0; row < size[1] * size[2]; ++row) {
          for (let i = 0; i < size[0] * 4; ++i) mean[i % 4] += halfToNumber(data[row * (bytesPerRow / 2) + i]);
        }
        buffer.destroy();
        levels.push({ size, mean: mean.map((v) => v / (size[0] * size[1] * size[2])) });
      }
      return levels;
    },
  };
}

/** White, as opaque as the value: linear, so that the opacities of cells averaged are those of the values between them */
export const OpacityProps: Partial<DirectVolumeProps> = {
  controlPoints: [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9].map((v) => Vec2.create(v, v)),
  alpha: 0.05,
  ignoreLight: true,
};

type Values = DirectVolumeValues & DirectVolumeLevelsValues;

/** An oblique line to look along */
const Oblique = Vec3.create(0.31, 0.47, 1);

/** The scene of one direct volume in `color`, white or the colors of its values by a list of them */
export async function createDirectVolumeScene(
  plugin: HeadlessPluginContext,
  volume: Volume,
  props = OpacityProps,
  colors?: readonly Color[],
) {
  const canvas = plugin.canvas3d!;
  canvas.setProps({
    renderer: { ...canvas.props.renderer, backgroundColor: Color(0x000000) },
    cameraFog: { name: 'off', params: {} },
  });
  const ctx = { graphics: canvas.graphics, ...plugin.representation.volume.themes };
  const { factory, getParams } = DirectVolumeRepresentationProvider;
  const repr = factory(ctx, getParams);
  const theme = {
    colorTheme: colors
      ? { name: 'volume-value', params: { colorList: { kind: 'interpolate', colors } } }
      : { name: 'uniform', params: { value: Color(0xffffff) } },
    sizeTheme: { name: 'uniform', params: {} },
  };
  const themeContext = { volume, locationKinds: ['position-location', 'direct-location'] };
  repr.setTheme(Theme.create(plugin.representation.volume.themes, themeContext as never, theme as never));
  await repr.createOrUpdate({ ...PD.getDefaultValues(getParams(ctx, volume)), ...props }, volume).run();
  canvas.add(repr);
  canvas.commit(true);
  const getValues = () => {
    return repr.renderObjects[0].values as unknown as Values;
  };

  /** the volume `share` of the picture's height */
  const look = (share: number, line = Oblique) => {
    const dimensions = volume.grid.cells.space.dimensions as Vec3;
    const toCartesian = Grid.getGridToCartesianTransform(volume.grid);
    const size = Math.max(...Vec3.mul(Vec3(), dimensions, Mat4.getScaling(Vec3(), toCartesian)));
    const target = Vec3.transformMat4(Vec3(), Vec3.scale(Vec3(), dimensions, 0.5), toCartesian);
    const { fov } = canvas.camera.state;
    const distance = size / share / (2 * Math.tan(fov / 2));
    const direction = Vec3.normalize(Vec3(), line);
    const position = Vec3.scaleAndAdd(Vec3(), target, direction, distance);
    canvas.camera.setState(
      { position, target, up: Vec3.create(0, 1, 0), radius: size, radiusMax: 20 * size, fog: 0 },
      0,
    );
  };

  /** A channel (red) of an image of `size` pixels, averaged over `scale` x `scale` of them drawn for each */
  const draw = async (size: number, scale = 1, channel = 0) => {
    const n = size * scale;
    const { data } = await plugin.getImageRaw({ width: n, height: n }, { antialiasing: { name: 'off', params: {} } });
    const out = new Float64Array(size * size);
    for (let y = 0; y < n; ++y) {
      for (let x = 0; x < n; ++x) {
        out[Math.floor(y / scale) * size + Math.floor(x / scale)] += data[4 * (y * n + x) + channel] / scale ** 2;
      }
    }
    return out;
  };

  const update = async (props: Partial<DirectVolumeProps>) => {
    await repr.createOrUpdate(props).run();
    canvas.update(repr);
    canvas.commit(true);
  };

  const hide = () => {
    canvas.remove(repr);
    canvas.commit(true);
  };

  return {
    /** whether the last image drawn was by its levels */
    isDrawnByLevels() {
      const { scene } = plugin.renderer.imagePass as unknown as { scene: Scene };
      return scene.volumes.renderables.some((r) => (r.values as unknown as Values).dLevels.ref.value);
    },
    look,
    draw,
    update,
    getValues,
    getLevelCount: () => getDirectVolumeLevelCount(volume.grid.cells.space.dimensions as Vec3),
    hide,
    close() {
      hide();
      repr.destroy();
    },
  };
}

/** mean and how far `image` is from `expected` a pixel, of the pixels either shows */
export function compareImages(image: Float64Array, expected: Float64Array) {
  let count = 0;
  let difference = 0;
  let sum = 0;
  let expectedSum = 0;
  for (let i = 0; i < image.length; ++i) {
    if (image[i] < 1 && expected[i] < 1) continue;
    count += 1;
    difference += Math.abs(image[i] - expected[i]);
    sum += image[i];
    expectedSum += expected[i];
  }
  return { difference: difference / count, mean: sum / count, expectedMean: expectedSum / count };
}

export type DirectVolumeScene = Awaited<ReturnType<typeof createDirectVolumeScene>>;
