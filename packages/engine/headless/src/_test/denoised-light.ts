/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { expect } from 'vitest';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { Camera } from '@molstar/graphics/canvas3d/camera';
import { DenoisePass, DenoiseSteps } from '@molstar/graphics/canvas3d/passes/denoise';
import { createRenderBuilder } from '@molstar/graphics/canvas3d/passes/pass-builder';
import { PassTargets } from '@molstar/graphics/canvas3d/passes/pass-targets';
import type { GraphicsContext } from '@molstar/graphics/gl/context';

// Illumination's denoise on made up surfaces, where what it leaves of their light is known: the shader is written twice
// (GLSL, WGSL), each backend's tests hold the same of theirs (`webgl-illumination`, `webgpu-illumination`).

const Size = 96;
/** the view's rectangle in the target from its top left, far off its center */
const View = { x: 9, y: 3, width: 51, height: 43 };
/** the view's lowest row, from the bottom */
const Bottom = Size - View.y - View.height;
/** how far the camera is from the surfaces */
const Distance = 100;

/** A plane, in view space */
interface Plane {
  readonly point: Vec3;
  readonly normal: Vec3;
}

/** A value of the pixel `x`, `y` from the bottom left */
type OfPixel<T> = (x: number, y: number) => T;

/** Pixels per unit of `camera` at `Distance` */
function getScale({ projection, state }: Camera) {
  return ((View.height / 2) * projection[5]) / (state.mode === 'perspective' ? Distance : 1);
}

/** The depth (`perspectiveDepthToViewZ`, `orthographicDepthToViewZ`) of `plane` where the pixel `x`, `y` sees it */
function getDepth({ projection: p, near, far, state }: Camera, plane: Plane, x: number, y: number) {
  const u = ((x + 0.5 - View.x) / View.width) * 2 - 1;
  const v = ((y + 0.5 - Bottom) / View.height) * 2 - 1;
  const n = plane.normal;
  const at = Vec3.dot(n, plane.point);
  if (state.mode === 'perspective') {
    const viewZ = at / (n[2] - (n[0] * (u + p[8])) / p[0] - (n[1] * (v + p[9])) / p[5]);
    return ((near * far) / -viewZ - near) / (far - near);
  }
  const viewZ = (at - (n[0] * (u - p[12])) / p[0] - (n[1] * (v - p[13])) / p[5]) / n[2];
  return (viewZ + far) / (far - near);
}

/** `packNormalToRGBA` */
function packNormal(n: Vec3) {
  const length = Math.abs(n[0]) + Math.abs(n[1]) + Math.abs(n[2]);
  const [x, y] = [n[0], n[1]].map((v) => Math.round((v / length / 2 + 0.5) * 4095));
  return [x >> 4, ((x & 15) << 4) | (y >> 8), y & 255].map((v) => v / 255);
}

/**
 * The light of the pixels of `camera`'s view denoised, by `tolerance`, or filled in from that of the first of each 2 x 2;
 * `surface`: what each sees, undefined the background
 */
async function denoise(
  graphics: GraphicsContext,
  camera: Camera,
  surface: OfPixel<Plane | undefined>,
  light: OfPixel<number>,
  tolerance: number | 'fill',
): Promise<OfPixel<number>> {
  const { x: left, width, height } = View;
  // WebGPU's rows go from the top
  const row = (y: number) => (graphics.capabilities.backend === 'webgpu' ? Size - 1 - y : y);
  const [lights, normals, depths] = [0, 1, 2].map(() => new Float32Array(Size * Size * 4));
  for (let y = 0; y < Size; ++y) {
    for (let x = 0; x < Size; ++x) {
      const i = (row(y) * Size + x) * 4;
      // beside the view another's, far brighter
      const inView = x >= left && y >= Bottom && x < left + width && y < Bottom + height;
      lights[i + 3] = inView ? light(x, y) : 1000;
      const plane = surface(x, y);
      if (!plane) continue;
      depths[i] = getDepth(camera, plane, x, y);
      normals.set(packNormal(plane.normal), i);
    }
  }
  const half = Math.ceil(Size / 2);
  const quarter = new Float32Array(half * half * 4);
  for (let i = 0; i < half * half; ++i) {
    const first = (Math.floor(i / half) * Size + (i % half)) * 2 * 4;
    quarter.set(lights.subarray(first, first + 4), i * 4);
  }
  const [tLight, tNormal, tDepth, tQuarter] = [lights, normals, depths, quarter].map((array) => {
    const texture = graphics.resources.texture('image-float32', 'rgba', 'float', 'nearest');
    const size = array === quarter ? half : Size;
    texture.load({ array, width: size, height: size });
    return texture;
  });
  const targets = new PassTargets(graphics);
  const pass = new DenoisePass(graphics, targets, tLight, tNormal, tDepth, tQuarter);
  const filled = targets.createRenderTarget(Size, Size, 'none', 'float32');
  try {
    const draw = () => {
      graphics.setViewport(left, View.y, width, height);
      graphics.setScissor(left, View.y, width, height);
      const b = createRenderBuilder(graphics);
      if (tolerance !== 'fill') return pass.render(b, camera, tLight, tolerance);
      pass.fill(b, camera, filled);
      return filled.texture;
    };
    // drawn again once its programs are compiled
    draw();
    await graphics.resources.pending.whenReady();
    const { array } = await graphics.readTextureData(draw());
    return (x, y) => array[(row(y) * Size + x) * 4 + 3];
  } finally {
    pass.destroy();
    targets.destroyAll();
    for (const t of [tLight, tNormal, tDepth, tQuarter]) t.destroy();
  }
}

/** The most `a` and `b` differ in the view, at least `margin` pixels from its border */
function getDifference(a: OfPixel<number>, b: OfPixel<number>, margin = 0) {
  let most = 0;
  for (let y = Bottom + margin; y < Bottom + View.height - margin; ++y) {
    for (let x = View.x + margin; x < View.x + View.width - margin; ++x) {
      most = Math.max(most, Math.abs(a(x, y) - b(x, y)));
    }
  }
  return most;
}

/** The denoise averages the light along a surface, slanted as it may be, and nothing past it */
export async function expectDenoised(graphics: GraphicsContext, mode: Camera.Mode) {
  const camera = new Camera({ mode }, { ...View });
  camera.update();
  /** any difference is noise */
  const Any = 1e4;
  const point = Vec3.create(0, 0, -Distance);
  const slanted: Plane = { point, normal: Vec3.normalize(Vec3(), Vec3.create(0.3, -0.4, 0.85)) };

  // the weights (1 2 1) / 4 of taps 1, 2, 4 and 8 pixels apart make a triangle
  const noise = (x: number, y: number) => (Math.imul(x * 73856093 + 1, y * 19349663 + 1) >>> 13) & 1;
  const reach = DenoiseSteps.reduce((a, b) => a + b);
  const average = (x0: number, y0: number) => {
    let sum = 0;
    for (let y = -reach; y <= reach; ++y) {
      for (let x = -reach; x <= reach; ++x) {
        sum += (reach + 1 - Math.abs(x)) * (reach + 1 - Math.abs(y)) * noise(x0 + x, y0 + y);
      }
    }
    return sum / (reach + 1) ** 4;
  };
  const averaged = await denoise(graphics, camera, () => slanted, noise, Any);
  // 0.0008; 0.13 and 0.18 without `getTargetProjection`
  expect(getDifference(averaged, average, reach)).toBeLessThan(0.003);
  // at the view's border of fewer pixels, none past it: 0.10; 50 with those past it
  expect(getDifference(averaged, () => 0.5)).toBeLessThan(0.15);

  // two surfaces less than three pixels apart, and the background
  const facing = (z: number): Plane => ({ point: Vec3.create(0, 0, z), normal: Vec3.create(0, 0, 1) });
  const surfaces = [facing(-Distance), facing(-Distance - 2.7 / getScale(camera)), undefined];
  const region = (x: number, y: number) => (y < Bottom + 18 ? 2 : x < 30 ? 0 : 1);
  const apart = await denoise(graphics, camera, (x, y) => surfaces[region(x, y)], region, Any);
  // 0.002; 0.47 with taps off the surface's plane, 1.06 with the background's
  expect(getDifference(apart, region)).toBeLessThan(0.01);

  // the edge of a shadow, a difference past the tolerance
  const shadow = (x: number) => (x < 30 ? 0 : 1);
  const kept = await denoise(graphics, camera, () => slanted, shadow, 0.2);
  // 0.0005; 0.47 with taps of any light
  expect(getDifference(kept, shadow)).toBeLessThan(0.01);
}

/** The light of one pixel in four is filled in along a surface, slanted as it may be, and nothing past it */
export async function expectFilled(graphics: GraphicsContext, mode: Camera.Mode) {
  const camera = new Camera({ mode }, { ...View });
  camera.update();
  const point = Vec3.create(0, 0, -Distance);
  const slanted: Plane = { point, normal: Vec3.normalize(Vec3(), Vec3.create(0.3, -0.4, 0.85)) };

  // light that changes evenly: each pixel's own, but for where the traced ones lie to one side
  const even = (x: number, y: number) => 0.01 * x + 0.02 * y;
  const along = await denoise(graphics, camera, () => slanted, even, 'fill');
  expect(getDifference(along, even, 3)).toBeLessThan(0.02);
  // none past the view's border, whose is far brighter
  expect(getDifference(along, even)).toBeLessThan(0.05);

  // two surfaces less than three pixels apart, and the background, without light
  const facing = (z: number): Plane => ({ point: Vec3.create(0, 0, z), normal: Vec3.create(0, 0, 1) });
  const surfaces = [facing(-Distance), facing(-Distance - 2.7 / getScale(camera)), undefined];
  const region = (x: number, y: number) => (y < Bottom + 18 ? 0 : x < 30 ? 1 : 2);
  const surface = (x: number, y: number) => surfaces[(region(x, y) + 2) % 3];
  const apart = await denoise(graphics, camera, surface, region, 'fill');
  expect(getDifference(apart, region)).toBeLessThan(0.01);

  // surfaces too small for a traced pixel: the light of what is around, none of the background's
  const small = (x: number, y: number) => (x % 7 === 3 && y % 5 === 2 ? surfaces[1] : surfaces[0]);
  const ones = await denoise(graphics, camera, small, () => 1, 'fill');
  expect(getDifference(ones, () => 1)).toBeLessThan(0.001);
}
