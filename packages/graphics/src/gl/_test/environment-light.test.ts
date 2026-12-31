/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it, vi } from 'vitest';
import {
  createRoomLight,
  EnvironmentRoughLevel,
  type EnvironmentLight,
  EnvironmentSize,
  type EnvironmentSourceName,
  EnvironmentSources,
  filterLight,
  finishBetweenFrames,
  forEachTexel,
  getDiffuseLight,
  getEnvironmentLight,
} from '../renderer/environment-light.js';
import { finish } from './slices.js';

type Direction = readonly [number, number, number];
const Rooms = Object.keys(EnvironmentSources) as EnvironmentSourceName[];
const RoomLights = Object.fromEntries(Rooms.map((name) => [name, finish(createRoomLight(name))])) as Record<
  EnvironmentSourceName,
  EnvironmentLight
>;

/** `count` evenly spread directions */
function getDirections(count: number): Direction[] {
  return Array.from({ length: count }, (_, i) => {
    const z = 1 - (2 * i + 1) / count;
    const r = Math.sqrt(1 - z * z);
    const a = i * Math.PI * (3 - Math.sqrt(5));
    return [r * Math.cos(a), r * Math.sin(a), z];
  });
}
const dot = (a: Direction, b: Direction) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];

const Around = getDirections(40_000);
/** The light of a room from all around, of a mean of 1 */
function getRoom(name: EnvironmentSourceName) {
  const c = new Float64Array(3);
  const light = Around.map(([x, y, z]) => {
    EnvironmentSources[name](c, x, y, z);
    return [c[0], c[1], c[2]];
  });
  const mean = light.reduce((sum, l) => sum + (l[0] + l[1] + l[2]) / 3, 0) / light.length;
  return light.map((l) => l.map((v) => v / mean));
}

/** The mean of `light` over all around, by `weight` of a direction */
function integrate(light: readonly number[][], weight: (d: Direction) => number) {
  const out = [0, 0, 0];
  let sum = 0;
  for (let i = 0; i < Around.length; ++i) {
    const w = weight(Around[i]);
    if (w <= 0) continue;
    sum += w;
    for (let c = 0; c < 3; ++c) out[c] += light[i][c] * w;
  }
  return out.map((v) => v / sum);
}

/** The root of the mean square and the largest of `a` */
const getErrors = (a: number[]) => ({
  rms: Math.sqrt(a.reduce((sum, v) => sum + v * v, 0) / a.length),
  most: Math.max(...a.map(Math.abs)),
});

/** The direction to a texel's center, by the faces of WebGL's and WebGPU's cube textures */
function getTexelDirection(size: number, face: number, x: number, y: number): Direction {
  const s = (2 * x + 1) / size - 1;
  const t = (2 * y + 1) / size - 1;
  const d = [
    [1, -t, -s],
    [-1, -t, s],
    [s, 1, t],
    [s, -1, -t],
    [s, -t, 1],
    [-s, -t, -1],
  ][face];
  const l = Math.hypot(...d);
  return [d[0] / l, d[1] / l, d[2] / l];
}

// against the light of the rooms themselves, gathered from 40,000 directions (graphics spec, environment.md)
describe('environment light', () => {
  for (const name of Rooms) {
    it(`${name}: what surfaces get`, () => {
      const room = getRoom(name);
      const light = getEnvironmentLight(RoomLights[name], 1, 'linear');
      const got = new Float64Array(3);
      const errors = getDirections(60).flatMap((n) => {
        const exact = integrate(room, (d) => dot(n, d));
        getDiffuseLight(got, light, ...n);
        return exact.map((v, c) => got[c] - v);
      });
      const { rms, most } = getErrors(errors);
      // nine numbers a color leave out what is narrow: 0.015 and 0.036 of the studio's lamps, 0.003 and 0.009 of the sky
      expect(rms).toBeLessThan(0.022);
      expect(most).toBeLessThan(0.05);
    });

    it(`${name}: what they mirror, by roughness`, () => {
      const room = getRoom(name);
      const { levels } = getEnvironmentLight(RoomLights[name], 1, 'linear');
      for (let level = 1; level <= EnvironmentRoughLevel; ++level) {
        const size = EnvironmentSize >> level;
        const a2 = (level / EnvironmentRoughLevel) ** 4;
        const errors: number[] = [];
        for (let i = 0; i < 18; ++i) {
          const [face, x, y] = [i % 6, (i * 7) % size, (i * 13) % size];
          const n = getTexelDirection(size, face, x, y);
          // GGX about the normal, the half vector between it and the direction, by the cosine
          const exact = integrate(room, (d) => {
            const cos = dot(n, d);
            return cos <= 0 ? 0 : cos / (((1 + cos) / 2) * (a2 - 1) + 1) ** 2;
          });
          const o = ((face * size + y) * size + x) * 4;
          exact.forEach((v, c) => errors.push(levels[level][o + c] - v));
        }
        const { rms, most } = getErrors(errors);
        // the studio's 0.016 and 0.034 at the first level, less at each after it, the sky's at most 0.003 and 0.007; 0.030
        // and 0.079 with half the samples, each read at the level that it stands for a texel of
        expect(rms).toBeLessThan(0.022);
        expect(most).toBeLessThan(0.05);
      }
    });
  }

  // of degrees across half of it, half of all light in it (an image's window, a softbox)
  for (const size of [3, 8, 20]) {
    it(`mirrors a lamp of ${size}° evenly`, () => {
      const l = Math.hypot(0.3, 0.8, 0.5);
      const toLamp: Direction = [0.3 / l, 0.8 / l, 0.5 / l];
      const directions: Direction[] = [];
      const solidAngles: number[] = [];
      let [all, inLamp] = [0, 0];
      const isLamp = (d: Direction) => dot(d, toLamp) > Math.cos((size * Math.PI) / 180);
      forEachTexel(EnvironmentSize, (x, y, z, _, length) => {
        directions.push([x, y, z]);
        solidAngles.push(1 / length ** 3);
        all += 1 / length ** 3;
        if (isLamp([x, y, z])) inLamp += 1 / length ** 3;
      });
      const light = directions.map((d) => (0.5 * all) / (isLamp(d) ? inLamp : all - inLamp));
      const image = Float32Array.from({ length: directions.length * 4 }, (_, i) => light[i >> 2]);
      const { levels } = finish(filterLight(image));
      for (const level of [1, 2]) {
        const a2 = (level / EnvironmentRoughLevel) ** 4;
        const near: [Direction, number][] = [];
        forEachTexel(EnvironmentSize >> level, (x, y, z, i) => {
          if (dot([x, y, z], toLamp) > 0.9) near.push([[x, y, z], i]);
        });
        const stride = Math.ceil(near.length / 60);
        let [most, peak] = [0, 0];
        for (let k = 0; k < near.length; k += stride) {
          const [n, at] = near[k];
          let [sum, weights] = [0, 0];
          for (let i = 0; i < directions.length; ++i) {
            const cos = dot(n, directions[i]);
            if (cos <= 0) continue;
            const w = (solidAngles[i] * cos) / (((1 + cos) / 2) * (a2 - 1) + 1) ** 2;
            sum += w * light[i];
            weights += w;
          }
          const exact = sum / weights;
          peak = Math.max(peak, exact);
          most = Math.max(most, Math.abs(levels[level][at * 4] - exact));
        }
        // 0.25 at most; 2.08 at 8 degrees and 0.56 at 20 where only a few of its texels are taken out
        expect(most, `level ${level}, of ${peak}`).toBeLessThan(0.5);
      }
    });
  }

  it('has a mean of 1 in either color space: the ambient light keeps its strength', () => {
    const got = new Float64Array(3);
    for (const name of Rooms) {
      for (const colorSpace of ['linear', 'display'] as const) {
        const light = getEnvironmentLight(RoomLights[name], 1, colorSpace);
        let sum = 0;
        for (const d of getDirections(1000)) {
          getDiffuseLight(got, light, ...d);
          sum += (got[0] + got[1] + got[2]) / 3 / 1000;
        }
        expect(sum).toBeCloseTo(1, 2);
      }
    }
  });

  it('is gray without saturation, and as bright', () => {
    const color = getEnvironmentLight(RoomLights.sky, 1, 'linear');
    const gray = getEnvironmentLight(RoomLights.sky, 0, 'linear');
    const expectGray = (a: Float32Array, b: Float32Array, stride: number) => {
      for (let i = 0; i < a.length; i += stride * (a.length > 1000 ? 101 : 1)) {
        const mean = (a[i] + a[i + 1] + a[i + 2]) / 3;
        for (let c = 0; c < 3; ++c) expect(b[i + c]).toBeCloseTo(mean, 5);
      }
    };
    expectGray(color.diffuse, gray.diffuse, 3);
    color.levels.forEach((l, i) => expectGray(l, gray.levels[i], 4));
  });

  it('has the levels of a cube texture, down to a texel', () => {
    const { levels } = getEnvironmentLight(RoomLights.studio, 1, 'display');
    expect(levels.map((l) => l.length)).toEqual([128, 64, 32, 16, 8, 4, 2, 1].map((s) => s * s * 6 * 4));
  });
});

describe('work done between frames', () => {
  /** Slices that each take `ms` of a clock of their own; how many were made */
  function createWork(ms: number, count: number) {
    let time = 0;
    vi.spyOn(process, 'hrtime').mockImplementation(() => [0, time * 1e6]);
    const work = { made: 0 };
    function* make() {
      for (; work.made < count; ++work.made) {
        time += ms;
        yield;
      }
      return 'made';
    }
    return { work, slices: make() };
  }
  /** the most slices made in a turn of the event loop */
  async function getMostAtOnce(work: { made: number }, done: Promise<unknown>) {
    let [most, before, isDone] = [work.made, work.made, false];
    void done.then(() => (isDone = true));
    while (!isDone) {
      await new Promise((resolve) => setImmediate(resolve));
      most = Math.max(most, work.made - before);
      before = work.made;
    }
    return most;
  }

  it('makes nothing at once, then gives way after some milliseconds', async () => {
    const { work, slices } = createWork(3, 20);
    const done = finishBetweenFrames(slices);
    expect(work.made).toBe(0);
    // (3 of 3 ms pass the 8)
    expect(await getMostAtOnce(work, done)).toBeLessThanOrEqual(3);
    expect(await done).toBe('made');
    expect(work.made).toBe(20);
  });

  it('stops once it is dropped', async () => {
    const { work, slices } = createWork(3, 20);
    expect(await finishBetweenFrames(slices, () => work.made >= 5)).toBeUndefined();
    expect(work.made).toBeLessThan(7);
  });
});
