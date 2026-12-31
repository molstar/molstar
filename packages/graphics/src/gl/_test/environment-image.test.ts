/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { parseHdr } from '@molstar/io/reader/hdr/parser';
import { createHdrPanorama } from '@molstar/test-harness/hdr';
import {
  averageImage,
  createPanoramaLight,
  createSkyboxLight,
  fromDecodedImage,
  fromHdrFile,
  PanoramaSize,
  type Pixels,
} from '../renderer/environment-image.js';
import {
  type EnvironmentLight,
  EnvironmentRoughLevel,
  EnvironmentSize,
  forEachTexel,
  getDiffuseLight,
} from '../renderer/environment-light.js';
import { finish } from './slices.js';

type Direction = readonly [x: number, y: number, z: number];

async function readPanorama(width: number, getLight: Parameters<typeof createHdrPanorama>[1]) {
  const parsed = await parseHdr(createHdrPanorama(width, getLight)).run();
  if (parsed.isError) throw new Error(parsed.message);
  return finish(createPanoramaLight(finish(averageImage(fromHdrFile(parsed.result), ...PanoramaSize))));
}

/** The light of `level` at the texel whose center is the closest to a direction, over the mean of all */
function getLightFrom({ levels }: EnvironmentLight, [x, y, z]: Direction, level = 0) {
  let closest = -1;
  let at = 0;
  forEachTexel(EnvironmentSize >> level, (tx, ty, tz, i) => {
    const c = tx * x + ty * y + tz * z;
    if (c > closest) [closest, at] = [c, i];
  });
  return Array.from(levels[level].subarray(at * 4, at * 4 + 3));
}

/** Red, green or blue where the light is that alone, or two of them */
const nameColor = (c: number[]) => ['r', 'g', 'b'].filter((_, i) => c[i] > Math.max(...c) / 2).join('');

// images as light (graphics spec, environment.md §4)
describe('the light of images', () => {
  it('has the middle of a panorama in front, its right on the right, its top above', async () => {
    const light = await readPanorama(64, (x, y, z) => [
      +(z < -0.8 || y > 0.8 || y < -0.8),
      +(x > 0.8 || y > 0.8 || z > 0.8),
      +(x < -0.8 || y < -0.8 || z > 0.8),
    ]);
    const seen: { [side: string]: Direction } = {
      r: [0, 0, -1],
      g: [1, 0, 0],
      b: [-1, 0, 0],
      rg: [0, 1, 0],
      rb: [0, -1, 0],
      gb: [0, 0, 1],
    };
    for (const [color, direction] of Object.entries(seen)) {
      expect(nameColor(getLightFrom(light, direction)), `${direction}`).toBe(color);
    }
  });

  it("has a skybox's faces as the cube texture of the background is given them", () => {
    // each of its own brightness, brighter to the right and more so to the bottom
    const getPixel = (f: number, x: number, y: number) => 1 + f * 0.1 + x * 0.02 + y * 0.04;
    const faces = Array.from({ length: 6 }, (_, f): Pixels => {
      const rgb = Float32Array.from({ length: 4 * 4 * 3 }, (_, i) => getPixel(f, Math.floor(i / 3) % 4, (i / 12) | 0));
      return { width: 4, height: 4, rgb };
    });
    const { levels } = finish(createSkyboxLight(faces));
    // the finest level at the centers of the four texels across and down, the mean of all 1
    const n = EnvironmentSize;
    let scale = 0;
    for (let f = 0; f < 6; ++f) {
      for (let y = 0; y < 4; ++y) {
        for (let x = 0; x < 4; ++x) {
          const at = (v: number) => ((v + 0.5) * n) / 4;
          // (between two texels)
          const row = (f * n + at(y)) * n + at(x);
          const v = (levels[0][row * 4] + levels[0][(row - n - 1) * 4]) / 2;
          scale ||= v / getPixel(f, x, y);
          // (a pixel at a side is held there, half a texel off)
          expect(Math.abs(v / scale - getPixel(f, x, y))).toBeLessThan(0.002);
        }
      }
    }
  });

  it('averages light, not the bytes that stand for it, and loses none of it', () => {
    // black and white in turns: half of white, where the mean of the bytes is a fifth
    const data = Uint8Array.from({ length: 8 * 8 * 4 }, (_, i) => (((i >> 2) + (i >> 5)) % 2 ? 255 : 0));
    const half = finish(averageImage(fromDecodedImage({ width: 8, height: 8, data }), 2, 2));
    expect([half.width, half.height]).toEqual([2, 2]);
    for (const v of half.rgb) expect(v).toBeCloseTo(0.5, 6);

    // a lamp of one pixel, wherever it is and whatever the sizes
    for (const [x, y] of [
      [0, 0],
      [6, 3],
      [12, 8],
      [5, 0],
    ]) {
      const lamp = {
        width: 13,
        height: 9,
        readRow: (out: Float32Array, row: number) => {
          out.fill(0);
          if (row === y) out.fill(1000, x * 3, x * 3 + 3);
        },
      };
      const { width, height, rgb } = finish(averageImage(lamp, 5, 4));
      const mean = rgb.reduce((sum, v) => sum + v, 0) / 3 / (width * height);
      expect(mean).toBeCloseTo(1000 / (13 * 9), 3);
    }

    // what is small stays as it is
    const small = finish(averageImage(fromDecodedImage({ width: 8, height: 8, data }), 128, 128));
    expect(Array.from(small.rgb.subarray(0, 9))).toEqual([0, 0, 0, 1, 1, 1, 0, 0, 0]);
  });

  it('has a sun as bright as it is, on what it lights and in what mirrors it', async () => {
    // in an even sky, a pixel or two of the picture with half of the light in them
    const l = Math.hypot(0.4, 0.6, 0.7);
    const toSun: Direction = [0.4 / l, 0.6 / l, 0.7 / l];
    const cosine = ([x, y, z]: Direction) => x * toSun[0] + y * toSun[1] + z * toSun[2];
    const isSun = (x: number, y: number, z: number) => cosine([x, y, z]) > 0.99997;
    const width = 1024;
    let share = 0;
    createHdrPanorama(width, (x, y, z) => {
      // (the part of all directions that a pixel is)
      if (isSun(x, y, z)) share += (Math.PI * Math.hypot(x, z)) / width ** 2;
      return [0, 0, 0];
    });
    const light = await readPanorama(width, (x, y, z) =>
      isSun(x, y, z) ? [1 / share, 1 / share, 1 / share] : [1, 1, 1],
    );

    const got = new Float64Array(3);
    const errors: number[] = [];
    forEachTexel(4, (x, y, z) => {
      getDiffuseLight(got, light, x, y, z);
      errors.push(Math.abs(Math.max(got[0], 0) - (0.5 + 2 * Math.max(cosine([x, y, z]), 0))));
    });
    // what nine numbers leave of a cosine: 0.17 of 2.5 at most
    expect(Math.max(...errors)).toBeLessThan(0.25);

    for (let level = 1; level <= EnvironmentRoughLevel; ++level) {
      const size = EnvironmentSize >> level;
      const a2 = (level / EnvironmentRoughLevel) ** 4;
      const lobe = (c: number) => (c <= 0 ? 0 : c / (((1 + c) / 2) * (a2 - 1) + 1) ** 2);
      let all = 0;
      const count = 100_000;
      for (let i = 0; i < count; ++i) all += (lobe((i + 0.5) / count) * 2 * Math.PI) / count;
      let most = 0;
      let peak = 0;
      forEachTexel(size, (x, y, z, i) => {
        const exact = 0.5 + (0.5 * 4 * Math.PI * lobe(cosine([x, y, z]))) / all;
        peak = Math.max(peak, exact);
        most = Math.max(most, Math.abs(light.levels[level][i * 4] - exact));
      });
      // 0.021 at the first level, 0.005 at the next and less at the others; 0.8 to 13 where the brightest texels are
      // sampled as the others are
      expect(most / peak, `level ${level}, of ${peak}`).toBeLessThan(0.05);
    }
  });

  it('is not made of an image without light', () => {
    const data = new Uint8Array(4 * 2 * 4);
    const black = finish(averageImage(fromDecodedImage({ width: 4, height: 2, data }), ...PanoramaSize));
    expect(() => finish(createPanoramaLight(black))).toThrow('without light');
  });
});
