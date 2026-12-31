/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { OrderedSet } from '@molstar/core/data/int';
import { ShapeGroup } from '@molstar/model/model/shape/shape';
import { Mat3, Mat4, Quat, Vec2, Vec3, Vec4 } from '@molstar/core/math/linear-algebra';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { GaussianSplats } from '@molstar/graphics/geo/geometry/gaussian-splats/gaussian-splats';
import { setSplat } from '@molstar/graphics/geo/geometry/gaussian-splats/splat-data';
import { int32ToFloatBits } from '@molstar/graphics/geo/geometry/center-group';
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { MeshBuilder } from '@molstar/graphics/geo/geometry/mesh/mesh-builder';
import * as Shape from '@molstar/graphics/geo/shape/shape';
import { ShapeRepresentation } from '@molstar/graphics/repr/shape/representation';
import type { PostprocessingProps } from '@molstar/graphics/canvas3d/passes/postprocessing';
import type { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

const Size = 128;

const NoPostprocessing: Partial<PostprocessingProps> = {
  occlusion: { name: 'off', params: {} },
  outline: { name: 'off', params: {} },
  antialiasing: { name: 'off', params: {} },
  shadow: { name: 'off', params: {} },
};

interface Splat {
  center?: Vec3;
  scale: Vec3;
  q?: Quat;
  /** the amplitude, per channel where more than one */
  density: number | number[];
}

type Channel = { window: [number, number]; color: Color };
const White: Channel = { window: [0, 1], color: Color(0xffffff) };

/** `list` as splats that add light, a group each; `scale` the light a window's 1 stands for */
function lightRepr(list: Splat[], scale: number) {
  const { positionGroup, splatData } = GaussianSplats.createArrays(list.length);
  const density = new Float32Array(list.length * 4);
  list.forEach(({ center = Vec3(), scale: s, q = Quat.identity(), density: d }, i) => {
    positionGroup.set([center[0], center[1], center[2], int32ToFloatBits(i)], i * 4);
    setSplat(splatData, i, Math.log(s[0]), Math.log(s[1]), Math.log(s[2]), q[0], q[1], q[2], q[3], 1);
    density.set(Array.isArray(d) ? d : [d], i * 4);
  });
  const splats = GaussianSplats.create(positionGroup, splatData, list.length, undefined, undefined, {
    density,
    scale: Vec4.create(scale, scale, scale, scale),
  });
  return ShapeRepresentation(
    () =>
      Shape.create(
        'splats',
        {},
        splats,
        () => Color(0xffffff),
        () => 1,
        (g) => `splat ${g}`,
      ),
    GaussianSplats.Utils,
  );
}

/** A black square across the view in the plane at `z` */
function wallRepr(z: number) {
  const builder = MeshBuilder.createState(8, 8);
  builder.currentGroup = 0;
  const corners = [-50, -50, 50, -50, 50, 50, -50, 50];
  const at = (i: number) => Vec3.create(corners[i * 2], corners[i * 2 + 1], z);
  MeshBuilder.addTriangle(builder, at(0), at(1), at(2));
  MeshBuilder.addTriangle(builder, at(2), at(3), at(0));
  return ShapeRepresentation(
    () =>
      Shape.create(
        'wall',
        {},
        MeshBuilder.getMesh(builder),
        () => Color(0x000000),
        () => 1,
        () => 'wall',
      ),
    Mesh.Utils,
  );
}

const Sqrt2Pi = Math.sqrt(2 * Math.PI);

const rotationOf = ({ q }: Splat) => Mat3.fromMat4(Mat3(), Mat4.fromQuat(Mat4(), q ?? Quat.identity()));

/** The light of `splat` along the ray from `o` in the direction `d` (a unit): the closed form */
function lightAlong(splat: Splat, o: Vec3, d: Vec3) {
  const R = rotationOf(splat);
  const center = splat.center ?? Vec3.origin;
  const amplitude = Array.isArray(splat.density) ? splat.density[0] : splat.density;
  // in the splat's own frame, in standard deviations
  const local = (v: Vec3) =>
    [0, 1, 2].map((c) => (R[c * 3] * v[0] + R[c * 3 + 1] * v[1] + R[c * 3 + 2] * v[2]) / splat.scale[c]);
  const m = local(Vec3.sub(Vec3(), o, center));
  const l = local(d);
  const dot = (a: number[], b: number[]) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  const s2 = 1 / dot(l, l);
  return amplitude * Sqrt2Pi * Math.sqrt(s2) * Math.exp(-0.5 * (dot(m, m) - s2 * dot(m, l) ** 2));
}

/** All the light of `splat` in an orthographic view: its integral over space */
const totalOf = ({ scale, density }: Splat) => (density as number) * Sqrt2Pi ** 3 * scale[0] * scale[1] * scale[2];

describe.skipIf(!WebGPU.module)('gaussian splats that add light on WebGPU', () => {
  let plugin: HeadlessPluginContext;
  beforeAll(async () => {
    plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size }, { own: true });
    await plugin.init();
    plugin.canvas3d!.setProps({
      renderer: { backgroundColor: Color(0x000000) },
      cameraFog: { name: 'off', params: {} },
      camera: { mode: 'orthographic' },
    });
  }, 60_000);
  afterAll(() => plugin?.dispose());

  interface Options {
    /** the light shown as 1 */
    scale: number;
    /** half the view's height in units */
    radius?: number;
    channels?: Channel[];
    props?: Partial<PD.Values<GaussianSplats.Params>>;
    /** a black square in the plane z = `surface`, across the view */
    surface?: number;
    /** done with the scene drawn, before it is removed */
    then?: () => Promise<void>;
  }

  /** The image of `list` seen along -z, one sample a pixel; and the pixels a unit */
  async function render(
    list: Splat[],
    { scale, radius = 10, channels = [White], props: more, surface, then }: Options,
  ) {
    const canvas = plugin.canvas3d!;
    const repr = lightRepr(list, scale);
    const props: PD.Values<GaussianSplats.Params> = {
      ...PD.getDefaultValues(GaussianSplats.Params),
      kernelSize: 4,
      light: { name: 'on', params: { channels } },
      ...more,
    };
    await repr.createOrUpdate(props, {}).run();
    const wall = surface === undefined ? undefined : wallRepr(surface);
    await wall?.createOrUpdate({ ignoreLight: true }, {}).run();
    canvas.add(repr);
    if (wall) canvas.add(wall);
    canvas.commit(true);
    try {
      const { camera, graphics } = canvas;
      const distance = radius / Math.tan(camera.state.fov / 2);
      camera.setState({ position: Vec3.create(0, 0, distance), target: Vec3(), up: Vec3.unitY, radius: 40 }, 0);
      const draw = () => plugin.getImageRaw({ width: Size, height: Size }, NoPostprocessing);
      // its pipelines compile in the background: rendered again once they are ready
      await draw();
      await graphics.resources.pending.whenReady();
      const image = await draw();
      await then?.();
      expect(graphics.takeErrors?.() ?? []).toEqual([]);
      return { data: image.data, pxPerUnit: Size / 2 / radius };
    } finally {
      canvas.remove(repr);
      if (wall) canvas.remove(wall);
      wall?.destroy();
      canvas.commit(true);
      repr.destroy();
    }
  }

  /** The light of the image's channel `c`, a value a pixel */
  const channel = (data: ArrayLike<number>, c: number, scale: number) =>
    Array.from({ length: Size * Size }, (_, i) => (data[i * 4 + c] / 255) * scale);
  const sum = (values: number[]) => values.reduce((a, b) => a + b, 0);

  /** The closed form at pixel `x`, `y` (from the top left) */
  const expectedAt = (list: Splat[], x: number, y: number, pxPerUnit: number) => {
    const o = Vec3.create((x + 0.5 - Size / 2) / pxPerUnit, (Size / 2 - y - 0.5) / pxPerUnit, 0);
    return list.reduce((a, s) => a + lightAlong(s, o, Vec3.create(0, 0, -1)), 0);
  };

  it('a splat turned about: the line integral at every pixel, the same light in all', {
    tags: ['medium'],
    timeout: 60_000,
  }, async () => {
    const splat = { scale: Vec3.create(2.5, 1, 0.7), density: 0.5 };
    const turns = [
      Quat.identity(),
      // end on: brighter for being long
      Quat.setAxisAngle(Quat(), Vec3.unitY, Math.PI / 2),
      Quat.normalize(Quat(), Quat.create(0.3, 0.5, -0.2, 0.7)),
    ];
    const peaks: number[] = [];
    for (const q of turns) {
      const list = [{ ...splat, q }];
      const { data, pxPerUnit } = await render(list, { scale: 4 });
      const values = channel(data, 0, 4);
      for (let y = 0; y < Size; y += 5) {
        for (let x = 0; x < Size; x += 5) {
          // the dilation (0.3 px²) takes 1.1 % of the brightest peak (3.1: 0.034), half a step of the 8 bits is 0.008
          expect(Math.abs(values[y * Size + x] - expectedAt(list, x, y, pxPerUnit))).toBeLessThan(0.045);
        }
      }
      expect(sum(values) / pxPerUnit ** 2 / totalOf(list[0])).toBeCloseTo(1, 1);
      peaks.push(Math.max(...values));
    }
    // 3.57, by the pixel's center and the dilation 3.53: 195.7 to 55.5 of 255, which 8 bits make 3.50 or 3.56 (the
    // rounding of 55.5 is the driver's); a length not counted: 1
    expect(Math.abs(peaks[1] / peaks[0] - 2.5 / 0.7)).toBeLessThan(0.1);
  });

  it('a needle end on is as bright as it is long', async () => {
    // three standard deviations of it up to the near plane, 9 units from its center
    const list = [{ scale: Vec3.create(1, 1, 3), density: 0.3 }];
    const { data } = await render(list, { scale: 3 });
    // a sqrt(2 PI) s
    expect(Math.max(...channel(data, 0, 3)) / (0.3 * Sqrt2Pi * 3)).toBeCloseTo(1, 1);
  }, 60_000);

  it('gives the same light from near and from far, also under a pixel', {
    tags: ['medium'],
    timeout: 60_000,
  }, async () => {
    const splat = { scale: Vec3.create(0.4, 0.3, 0.5), density: 1 };
    // 16, 1.6 and 0.32 pixels a unit
    for (const radius of [4, 40, 200]) {
      const pxPerUnit = Size / 2 / radius;
      // the peak near 1, of the dilated splat
      const area = 2 * Math.PI * Math.sqrt((0.16 * pxPerUnit ** 2 + 0.3) * (0.09 * pxPerUnit ** 2 + 0.3));
      const scale = (totalOf(splat) * pxPerUnit ** 2) / area / 0.95;
      const { data } = await render([splat], { scale, radius });
      expect(sum(channel(data, 0, scale)) / pxPerUnit ** 2 / totalOf(splat)).toBeGreaterThan(0.96);
      expect(sum(channel(data, 0, scale)) / pxPerUnit ** 2 / totalOf(splat)).toBeLessThan(1.04);
    }
  });

  /** `count` faint splats about the center, the same for the same count */
  function faint(count: number): Splat[] {
    let seed = 1;
    const random = () => (seed = (seed * 16807) % 2147483647) / 2147483647;
    return Array.from({ length: count }, () => ({
      center: Vec3.create((random() - 0.5) * 6, (random() - 0.5) * 6, (random() - 0.5) * 6),
      scale: Vec3.create(0.5 + random(), 0.5 + random(), 0.5 + random()),
      q: Quat.normalize(Quat(), Quat.create(random(), random(), random(), random())),
      density: 0.01,
    }));
  }

  it('a thousand splats, each fainter than a step of the image, add up; in any order alike', {
    tags: ['medium'],
    timeout: 60_000,
  }, async () => {
    const list = faint(1000);
    const scale = 5;
    // each at most half a step
    expect((0.01 * Sqrt2Pi * 1.5) / scale).toBeLessThan(2 / 255);
    const { data, pxPerUnit } = await render(list, { scale });
    const values = channel(data, 0, scale);
    let peak = 0;
    for (let y = 2; y < Size; y += 9) {
      for (let x = 2; x < Size; x += 9) {
        const expected = expectedAt(list, x, y, pxPerUnit);
        peak = Math.max(peak, expected);
        expect(Math.abs(values[y * Size + x] - expected)).toBeLessThan(0.06);
      }
    }
    expect(peak).toBeGreaterThan(0.5 * scale);
    const shuffled = await render([...list].reverse(), { scale });
    let most = 0;
    for (let i = 0; i < data.length; ++i) most = Math.max(most, Math.abs(data[i] - shuffled.data[i]));
    // a step where the sums in floats round apart
    expect(most).toBeLessThanOrEqual(1);
  });

  it('sums channels apart, each through its window and color', async () => {
    // both along the same rays, one in front of the other
    const list = [
      { center: Vec3.create(0, 0, 3), scale: Vec3.create(2, 2, 2), density: [1 / (Sqrt2Pi * 2), 0] },
      { center: Vec3.create(0, 0, -3), scale: Vec3.create(2, 2, 2), density: [0, 0.5 / (Sqrt2Pi * 2)] },
    ];
    const channels: Channel[] = [
      { window: [0, 2], color: Color(0xff0000) },
      { window: [0.25, 0.5], color: Color(0x0000ff) },
    ];
    const { data } = await render(list, { scale: 1, channels });
    const at = (x: number) => [...data.slice(((Size / 2) * Size + x) * 4, ((Size / 2) * Size + x) * 4 + 3)];
    // the first half way in its window, the second at its end
    const [r, g, b] = at(Size / 2);
    expect(r / 255).toBeCloseTo(0.5, 1);
    expect(g).toBe(0);
    expect(b / 255).toBeGreaterThan(0.93);
    // two standard deviations out, the second under its window's start
    const [r2, , b2] = at(Size / 2 + Math.round(4 * 6.4));
    expect(r2 / 255).toBeCloseTo(0.5 * Math.exp(-2), 1);
    expect(b2).toBe(0);
  }, 60_000);

  // long and turned: its brightest points on the rays are not at its center's depth
  const tilted: Splat = {
    scale: Vec3.create(3, 1, 1),
    q: Quat.setAxisAngle(Quat(), Vec3.unitY, Math.PI / 4),
    density: 0.5,
  };

  /** The light of `tilted` in front of the plane z = 0, summed along the ray at pixel `x` of the middle row */
  function lightInFront(x: number, pxPerUnit: number) {
    const R = rotationOf(tilted);
    const px = (x + 0.5 - Size / 2) / pxPerUnit;
    const py = -0.5 / pxPerUnit;
    const step = 0.02;
    let sum = 0;
    for (let z = step / 2; z < 15; z += step) {
      let d2 = 0;
      for (let c = 0; c < 3; ++c) {
        d2 += ((R[c * 3] * px + R[c * 3 + 1] * py + R[c * 3 + 2] * z) / tilted.scale[c]) ** 2;
      }
      sum += (tilted.density as number) * Math.exp(-0.5 * d2) * step;
    }
    return sum;
  }

  it('a surface through a splat hides the light behind it, half at its middle; a clip plane likewise', {
    tags: ['medium'],
    timeout: 60_000,
  }, async () => {
    const scale = 3;
    const whole = channel((await render([tilted], { scale })).data, 0, scale);
    const plane = {
      type: 'plane' as const,
      invert: false,
      position: Vec3(),
      // the plane's normal along the view
      rotation: { axis: Vec3.create(1, 0, 0), angle: 90 },
      scale: Vec3.create(1, 1, 1),
      transform: Mat4.identity(),
    };
    const clip = (invert: boolean) => ({
      props: { clip: { variant: 'pixel' as const, objects: [{ ...plane, invert }] } },
    });
    const { data, pxPerUnit } = await render([tilted], { scale, surface: 0 });
    const walled = channel(data, 0, scale);
    const sides = [];
    for (const invert of [false, true]) {
      sides.push(channel((await render([tilted], { scale, ...clip(invert) })).data, 0, scale));
    }
    const row = (Size / 2) * Size;
    expect(walled[row + Size / 2] / whole[row + Size / 2]).toBeCloseTo(0.5, 1);
    // which side the plane keeps: the one in front as much as the surface leaves
    const front = sum(sides[0].slice(row + 80, row + 90)) > sum(walled.slice(row + 80, row + 90)) * 1.5 ? 1 : 0;
    for (let x = 30; x < 100; x += 6) {
      expect(Math.abs(walled[row + x] - lightInFront(x, pxPerUnit))).toBeLessThan(0.05);
      expect(Math.abs(sides[front][row + x] - walled[row + x])).toBeLessThan(0.05);
      // the two sides make the whole
      expect(Math.abs(sides[0][row + x] + sides[1][row + x] - whole[row + x])).toBeLessThan(0.05);
    }
  });

  it('picks the brightest group on the ray, at the depth of its peak', async () => {
    const list = [
      // in front and faint, behind it and bright
      { center: Vec3.create(0, 0, 5), scale: Vec3.create(3, 3, 1), density: 0.05 },
      { center: Vec3.create(0, 0, -4), scale: Vec3.create(1, 1, 1), density: 1 },
    ];
    const picked: [group: number | undefined, z: number | undefined][] = [];
    await render(list, {
      scale: 3,
      then: async () => {
        const canvas = plugin.canvas3d!;
        const { pixelRatio } = canvas.graphics;
        const { pending } = canvas.graphics.resources;
        let time = 0;
        const pickAt = async (x: number) => {
          canvas.requestDraw();
          canvas.tick((time += 1000) as never, { isSynchronous: true });
          await pending.whenReady();
          const at = Vec2.create((Size / 2 + x * 6.4) / pixelRatio, Size / 2 / pixelRatio);
          const pick = await canvas.asyncIdentify(at)?.wait();
          if (!pick) return [undefined, undefined] as [undefined, undefined];
          const { loci } = canvas.getLoci(pick.id);
          const group = ShapeGroup.isLoci(loci) ? OrderedSet.getAt(loci.groups[0].ids, 0) : undefined;
          return [group, pick.position[2]] as [number | undefined, number];
        };
        for (let i = 0; i < 20 && (await pickAt(0))[0] === undefined; i++) await pending.whenReady();
        for (const x of [0, 4, 9.5]) picked.push(await pickAt(x));
      },
    });
    expect(picked.map((p) => p[0])).toEqual([1, 0, undefined]);
    expect(picked[0][1]).toBeCloseTo(-4, 0);
    expect(picked[1][1]).toBeCloseTo(5, 0);
  }, 60_000);
});
