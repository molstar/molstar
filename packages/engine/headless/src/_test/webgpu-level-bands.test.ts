/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { createRequire } from 'node:module';
import { describe, expect, it } from 'vitest';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { Sphere3D } from '@molstar/core/math/geometry/primitives/sphere3d';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ValueCell } from '@molstar/core/util/value-cell';
import type { LodLevelsValue } from '@molstar/graphics/geo/geometry/lod-levels';
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { MeshLodTolerance, setMeshLodLevels } from '@molstar/graphics/geo/geometry/mesh/mesh-levels';
import { Spheres } from '@molstar/graphics/geo/geometry/spheres/spheres';
import { SpheresBuilder } from '@molstar/graphics/geo/geometry/spheres/spheres-builder';
import { createTransform } from '@molstar/graphics/geo/geometry/transform-data';
import {
  canMergeRenderObjects,
  createMergedRenderObject,
  createRenderObject,
  type GraphicsRenderObject,
} from '@molstar/graphics/gl/render-object';
import { Renderer } from '@molstar/graphics/gl/renderer';
import { createFrame, getLevelSpread, LodView } from '@molstar/graphics/gl/renderable';
import type { LodFadeBy, LodFadeMode } from '@molstar/graphics/gl/lod-pixels';
import { Scene } from '@molstar/graphics/gl/scene';
import { Camera } from '@molstar/graphics/canvas3d/camera';
import { Viewport } from '@molstar/graphics/canvas3d/camera/util';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

const Size = 64;

const require = createRequire(import.meta.url);
let glModule: typeof import('gl') | undefined;
try {
  glModule = require('gl') as typeof import('gl');
  glModule(1, 1)?.getExtension('STACKGL_destroy_context')?.destroy();
} catch {
  glModule = undefined;
}

type Backend = 'webgpu' | 'webgl';

/** The levels' own props (`LodLevelsValue`) set on `cell`'s value, its levels as they are */
function setLevelsProps(cell: ValueCell<LodLevelsValue>, props: Partial<LodLevelsValue>) {
  const v = cell.ref.value;
  const levels = v.map((l) => [...l]) as unknown as LodLevelsValue;
  ValueCell.update(
    cell,
    Object.assign(levels, { pixelSize: v.pixelSize, ranges: v.ranges, fade: v.fade, ...props }) as LodLevelsValue,
  );
}

/**
 * `nx` by `ny` quads over x in [-w, w] and y in [-h, h], at depth `z = -tilt y` (the top farther from a camera on +z),
 * normals toward +z
 */
function plane(nx: number, ny: number, w: number, h: number, tilt = 0, shift = 0) {
  const vertices: number[] = [];
  const indices: number[] = [];
  for (let i = 0; i < nx; ++i) {
    for (let j = 0; j < ny; ++j) {
      const x0 = shift - w + (2 * w * i) / nx;
      const x1 = shift - w + (2 * w * (i + 1)) / nx;
      const y0 = shift - h + (2 * h * j) / ny;
      const y1 = shift - h + (2 * h * (j + 1)) / ny;
      const b = vertices.length / 3;
      vertices.push(x0, y0, -tilt * y0, x1, y0, -tilt * y0, x1, y1, -tilt * y1, x0, y1, -tilt * y1);
      indices.push(b, b + 1, b + 2, b, b + 2, b + 3);
    }
  }
  const count = vertices.length / 3;
  const normals = new Float32Array(count * 3);
  for (let i = 0; i < count; ++i) normals[i * 3 + 2] = 1;
  return Mesh.create(
    new Float32Array(vertices),
    new Uint32Array(indices),
    normals,
    new Uint32Array(count),
    count,
    indices.length / 3,
  );
}

/**
 * A mesh object of `mesh`, bounds of radius `radius`; with `levels` its coarser level `coarse` from `boundary` (Å a
 * pixel covers), a band `fade` before it, the levels' `props`
 */
function meshObject(
  mesh: Mesh,
  radius: number,
  levels?: { coarse: Mesh; boundary: number; fade: number; props: Partial<LodLevelsValue> },
) {
  if (levels) {
    const { coarse, boundary, fade, props } = levels;
    setMeshLodLevels(mesh, [{ mesh: coarse, error: boundary * MeshLodTolerance }], MeshLodTolerance, fade);
    setLevelsProps(mesh.lodLevels, props);
  }
  const p = { ...PD.getDefaultValues(Mesh.Params), doubleSided: true };
  const sphere = Sphere3D.create(Vec3(), radius);
  const transforms = Mat4.toArray(Mat4.identity(), new Float32Array(16), 0);
  const transform = createTransform(transforms, 1, sphere, p.cellSize, p.batchSize);
  mesh.setBoundingSphere(sphere);
  const values = Mesh.Utils.createValuesSimple(mesh, p, Color(0xff8800), 1, transform);
  return createRenderObject('mesh', values, Mesh.Utils.createRenderableState(p), -1);
}

/**
 * A sphere of radius 1 at the origin of two levels by size on screen, the coarser from `boundary` (Å a pixel covers)
 * and drawing nothing, a band `fade` before it; `levels` false: none
 */
function sphereObject(boundary: number, fade: number, props: Partial<LodLevelsValue>, levels = true) {
  const builder = SpheresBuilder.create(1, 1);
  builder.add(0, 0, 0, 0);
  const p = PD.getDefaultValues(Spheres.Params);
  const spheres = builder.getSpheres();
  const transforms = Mat4.toArray(Mat4.identity(), new Float32Array(16), 0);
  const transform = createTransform(transforms, 1, Sphere3D.create(Vec3(), 1), p.cellSize, p.batchSize);
  const values = Spheres.Utils.createValuesSimple(spheres, p, Color(0xff8800), 1, transform);
  if (levels) {
    const value = [
      [0, boundary, 6, 1, 1],
      [boundary, Infinity, 0, 1, 1],
    ] as unknown as LodLevelsValue;
    ValueCell.update(values.lodLevels, Object.assign(value, { pixelSize: 1, fade, ...props }) as LodLevelsValue);
  }
  return createRenderObject('spheres', values, Spheres.Utils.createRenderableState(p), -1);
}

type Harness = {
  renderer: Renderer;
  /** the camera at `distance` from the origin on +z, looking at it; the Å a pixel covers per Å of depth */
  look: (distance: number) => number;
  scene: (objects: GraphicsRenderObject[]) => Promise<Scene>;
  image: (scene: Scene) => Promise<number[]>;
};

async function withHarness(backend: Backend, run: (h: Harness) => Promise<void>) {
  const plugin =
    backend === 'webgpu'
      ? await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size })
      : new HeadlessPluginContext({ gl: glModule! }, DefaultPluginSpec(), { width: Size, height: Size }, {});
  try {
    await plugin.init();
    const graphics = plugin.canvas3d!.graphics;
    const camera = new Camera();
    Viewport.set(camera.viewport, 0, 0, Size, Size);
    const renderer = Renderer.create(graphics);
    const target = graphics.createRenderTarget(Size, Size, 'depth-stencil');
    const look = (distance: number) => {
      // the scene's radius 8 Å: its near and far planes about it
      camera.setState(
        { position: Vec3.create(0, 0, distance), target: Vec3(), up: Vec3.create(0, 1, 0), radius: 8, radiusMax: 8 },
        0,
      );
      camera.update();
      return LodView.set(LodView(), camera.projection, Size / graphics.pixelRatio, false).depthScale;
    };
    const scene = async (objects: GraphicsRenderObject[]) => {
      const s = Scene.create(graphics);
      for (const o of objects) s.add(o);
      s.commit();
      await graphics.resources.preparePipelines(
        renderer.collect({ name: 'opaque' }, s, graphics.describeTarget(target)),
      );
      return s;
    };
    const frame = async (s: Scene) => {
      // WebGL's programs linked before they draw (WebGPU's pipelines prepared with the scene)
      graphics.resources.finalizePrograms(undefined, true);
      renderer.update(camera, s, createFrame());
      renderer.prepareCull(s);
      graphics.beginRenderPass(target);
      renderer.setViewport(0, 0, Size, Size);
      renderer.clear(true);
      renderer.renderOpaque(s, camera);
      graphics.flush();
      const pixels = Array.from(await graphics.readRenderTarget(target, 0, 0, Size, Size));
      await graphics.resources.pending.whenReady();
      return pixels;
    };
    const image = async (s: Scene) => {
      await frame(s);
      await frame(s);
      return frame(s);
    };
    await run({ renderer, look, scene, image });
    target.destroy();
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  } finally {
    plugin.dispose();
  }
}

const isDrawn = (pixels: number[], i: number) => pixels.slice(i * 4, i * 4 + 4).join() !== pixels.slice(0, 4).join();
const covered = (pixels: number[]) => {
  let n = 0;
  for (let i = 0; i < Size * Size; ++i) if (isDrawn(pixels, i)) n++;
  return n;
};
/** the width of what is drawn, in pixels */
const extent = (pixels: number[]) => {
  let lo = Size;
  let hi = -1;
  for (let i = 0; i < Size * Size; ++i) {
    if (!isDrawn(pixels, i)) continue;
    lo = Math.min(lo, i % Size);
    hi = Math.max(hi, i % Size);
  }
  return hi < lo ? 0 : hi - lo + 1;
};

/**
 * A mesh's levels in a band by their fade mode: `dither` each pixel by one of the two, `none` and `size` (meshes as
 * none) both drawn whole; a sphere's levels by theirs: `size` shrinking across the band, `none` drawn whole
 */
/** How objects are drawn: their own, merged and culled on the CPU, merged and culled on the GPU */
type Drawn = 'unmerged' | 'merged' | 'gpu';

/** `make`'s objects drawn as `drawn`: merged, two of them in one object (drawn over each other) */
function drawnAs(drawn: Drawn, make: () => GraphicsRenderObject): GraphicsRenderObject[] {
  if (drawn === 'unmerged') return [make()];
  const members = [make(), make()];
  expect(canMergeRenderObjects(members)).toBe(true);
  return [createMergedRenderObject(members, drawn === 'gpu' ? { gpuCulling: true } : undefined)];
}

async function expectFadeModes(backend: Backend, drawn: Drawn = 'unmerged') {
  await withHarness(backend, async ({ look, scene, image }) => {
    const distance = 20;
    const k = look(distance);
    // the mesh's: its nearest point (its bounds' radius 2 before the plane) half way through a band of 0.3
    const fade = 0.3;
    // (spread by its placement, the band wide enough for either: WebGL1 spreads none)
    const boundary = ((distance - 2) / (1 - fade / 2)) * k * getLevelSpread(0, 0, 0);
    // the finer level a square of 4, the coarser one of 2 in its corner: told apart by what they cover
    const levels = (props: Partial<LodLevelsValue>) =>
      drawnAs(drawn, () =>
        meshObject(plane(2, 2, 2, 2), 2, { coarse: plane(1, 1, 1, 1, 0, 1), boundary, fade, props }),
      );
    const fine = await image(await scene([meshObject(plane(2, 2, 2, 2), 2)]));
    const coarse = await image(await scene([meshObject(plane(1, 1, 1, 1, 0, 1), 2)]));
    let union = 0;
    let both = 0;
    for (let i = 0; i < Size * Size; ++i) {
      if (isDrawn(fine, i) || isDrawn(coarse, i)) union++;
      if (isDrawn(fine, i) && isDrawn(coarse, i)) both++;
    }
    expect(union - both).toBeGreaterThan(100);
    const dither = covered(await image(await scene(levels({}))));
    // each pixel by one: of those one level alone covers, about half
    expect(dither).toBeLessThan(union - (union - both) / 4);
    for (const mode of ['none', 'size'] as LodFadeMode[]) {
      const pixels = await image(await scene(levels({ fadeMode: mode })));
      let n = 0;
      for (let i = 0; i < Size * Size; ++i) if (isDrawn(pixels, i) !== (isDrawn(fine, i) || isDrawn(coarse, i))) n++;
      expect(n, `mesh, ${mode}`).toBeLessThanOrEqual(2);
    }
    // merged: the meshes' alone
    if (drawn !== 'unmerged') return;

    // the sphere's: its center 8 Å away, its finer level's band from 0.5 of its boundary to it; its distance spread by
    // its placement by up to a quarter either way (`LevelSpread`): the boundary between 1.25 and 1.5 times it
    const near = 8;
    const sphereBoundary = 1.375 * near * look(near);
    const whole = extent(await image(await scene([sphereObject(sphereBoundary, 0.5, {}, false)])));
    expect(whole).toBeGreaterThan(8);
    const size = extent(await image(await scene([sphereObject(sphereBoundary, 0.5, { fadeMode: 'size' })])));
    expect(size, 'sphere, size').toBeGreaterThan(0);
    expect(size, 'sphere, size').toBeLessThan(whole * 0.95);
    const none = extent(await image(await scene([sphereObject(sphereBoundary, 0.5, { fadeMode: 'none' })])));
    expect(none, 'sphere, none').toBe(whole);
    // past the band: the finer level dropped, the coarser draws nothing
    look(near * 1.6);
    expect(covered(await image(await scene([sphereObject(sphereBoundary, 0.5, { fadeMode: 'size' })])))).toBe(0);
  });
}

/**
 * The pixels by the level the levels' debug tint shows (`RendererProps.debugLevels`): level 0 red, level 1 orange-yellow
 * (a hue of 0.13), of those saturated enough to read a hue from
 */
function countTints(pixels: number[]) {
  const counts = [0, 0];
  for (let i = 0; i < pixels.length; i += 4) {
    const [r, g, b] = [pixels[i], pixels[i + 1], pixels[i + 2]];
    if (r < 40 || r - Math.min(g, b) < 0.5 * r) continue;
    counts[g / r < 0.35 ? 0 : 1]++;
  }
  return counts;
}

/**
 * A large instance across its levels' boundary (a plane 6 Å high tilted 45° away, its near edge before the band, its
 * far edge past the boundary): by the instance one level, the finer (its nearest point's); by its parts or fragments
 * its near part the finer level's, its far part the coarser's, each pixel by one
 */
async function expectFadeBy(backend: Backend, drawn: Drawn = 'unmerged') {
  await withHarness(backend, async ({ renderer, look, scene, image }) => {
    renderer.setProps({ debugLevels: true });
    const distance = 20;
    const k = look(distance);
    // its depths 17 to 23 Å; its bounds' nearest point 14 Å: the coarser level drawn from 0.9 of 21 Å on
    // (spread by its placement)
    const boundary = 21 * k * getLevelSpread(0, 0, 0);
    const object = (fadeBy: LodFadeBy) =>
      meshObject(plane(8, 6, 4, 3, 1), 5.9, { coarse: plane(4, 3, 4, 3, 1), boundary, fade: 0.1, props: { fadeBy } });
    const objects = (fadeBy: LodFadeBy) => drawnAs(drawn, () => object(fadeBy));
    const counts: Record<string, number[]> = {};
    for (const by of ['instance', 'group', 'fragment'] as LodFadeBy[]) {
      const pixels = await image(await scene(objects(by)));
      counts[by] = [...countTints(pixels), covered(pixels)];
    }
    const [fine, coarse, total] = counts.instance;
    expect(fine, 'instance').toBeGreaterThan(200);
    expect(coarse, 'instance').toBe(0);
    for (const by of ['group', 'fragment']) {
      // as many drawn, each pixel by one level; a part each
      expect(Math.abs(counts[by][2] - total), by).toBeLessThanOrEqual(4);
      expect(counts[by][0], by).toBeGreaterThan(total * 0.2);
      expect(counts[by][1], by).toBeGreaterThan(total * 0.2);
    }
  });
}

describe.skipIf(!WebGPU.module)("where a level band's share is taken off the store on WebGPU", () => {
  it(
    'draws a large instance at one level by the instance, its near and far parts at two by part',
    {
      timeout: 60_000,
    },
    () => expectFadeBy('webgpu'),
  );
});

describe("where a level band's share is taken off the store on WebGL", () => {
  (glModule ? it : it.skip)(
    'draws a large instance at one level by the instance, its near and far parts at two by part',
    { tags: ['medium'], timeout: 60_000 },
    () => expectFadeBy('webgl'),
  );
});

describe.skipIf(!WebGPU.module)("a merged object's level band on WebGPU, on the CPU cull and the GPU cull", () => {
  for (const drawn of ['merged', 'gpu'] as const) {
    it(
      `draws large members at one level by the instance, their near and far parts at two by part (${drawn})`,
      {
        tags: ['medium'],
        timeout: 60_000,
      },
      () => expectFadeBy('webgpu', drawn),
    );
    it(`draws a mesh band dithered or whole by its mode (${drawn})`, { tags: ['medium'], timeout: 60_000 }, () =>
      expectFadeModes('webgpu', drawn),
    );
  }
});

describe("where a merged object's level band's share is taken on WebGL", () => {
  (glModule ? it : it.skip)(
    'draws large members at one level by the instance, their near and far parts at two by part',
    { tags: ['medium'], timeout: 60_000 },
    () => expectFadeBy('webgl', 'merged'),
  );
  (glModule ? it : it.skip)(
    'draws a mesh band dithered or whole by its mode',
    { tags: ['medium'], timeout: 60_000 },
    () => expectFadeModes('webgl', 'merged'),
  );
});

describe.skipIf(!WebGPU.module)("a level band's fade modes off the store on WebGPU", () => {
  it('draws a mesh band dithered or whole, a sphere band at its size or whole', { timeout: 60_000 }, () =>
    expectFadeModes('webgpu'),
  );
});

describe("a level band's fade modes off the store on WebGL", () => {
  (glModule ? it : it.skip)(
    'draws a mesh band dithered or whole, a sphere band at its size or whole',
    { tags: ['medium'], timeout: 60_000 },
    () => expectFadeModes('webgl'),
  );
});
