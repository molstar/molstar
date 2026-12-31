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
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { createTransform } from '@molstar/graphics/geo/geometry/transform-data';
import { createRenderObject, getNextMaterialId } from '@molstar/graphics/gl/render-object';
import { Renderer } from '@molstar/graphics/gl/renderer';
import { createFrame } from '@molstar/graphics/gl/renderable';
import { Scene } from '@molstar/graphics/gl/scene';
import { Camera } from '@molstar/graphics/canvas3d/camera';
import { Viewport } from '@molstar/graphics/canvas3d/camera/util';
import type { PluginContext } from '@molstar/engine/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

const Size = 32;

const require = createRequire(import.meta.url);
let glModule: typeof import('gl') | undefined;
try {
  glModule = require('gl') as typeof import('gl');
  glModule(1, 1)?.getExtension('STACKGL_destroy_context')?.destroy();
} catch {
  glModule = undefined;
}

/** a square of 2 about (`x`, 0), facing along z or away from it */
function square(x: number, towards: boolean, doubleSided: boolean, materialId: number) {
  const z = towards ? 1 : -1;
  const mesh = Mesh.create(
    new Float32Array([x - 1, -1, 0, x + 1, -1, 0, x + 1, 1, 0, x - 1, 1, 0]),
    new Uint32Array(towards ? [0, 1, 2, 0, 2, 3] : [0, 2, 1, 0, 3, 2]),
    new Float32Array([0, 0, z, 0, 0, z, 0, 0, z, 0, 0, z]),
    new Uint32Array(4),
    4,
    2,
  );
  const props = { ...PD.getDefaultValues(Mesh.Params), doubleSided };
  const sphere = Sphere3D.create(Vec3.create(x, 0, 0), 1.5);
  mesh.setBoundingSphere(sphere);
  const at = Mat4.toArray(Mat4.identity(), new Float32Array(16), 0);
  const transform = createTransform(at, 1, sphere, props.cellSize, props.batchSize);
  const values = Mesh.Utils.createValuesSimple(mesh, props, Color(0xff8800), 1, transform);
  return createRenderObject('mesh', values, Mesh.Utils.createRenderableState(props), materialId);
}

describe.each(['webgpu', 'webgl'] as const)('the sides of a mesh on %s', (backend) => {
  it.skipIf(backend === 'webgpu' ? !WebGPU.module : !glModule)(
    'are lit by the object, not by the last made of its material',
    async () => {
      const plugin: PluginContext =
        backend === 'webgpu'
          ? await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size })
          : new HeadlessPluginContext({ gl: glModule! }, DefaultPluginSpec(), { width: Size, height: Size }, {});
      try {
        await plugin.init();
        const ctx = plugin.canvas3d!.graphics;
        const camera = new Camera();
        Viewport.set(camera.viewport, 0, 0, Size, Size);
        camera.setState(camera.getFocus(Vec3(), 3), 0);
        camera.update();
        const renderer = Renderer.create(ctx);
        const target = ctx.createRenderTarget(Size, Size, 'depth-stencil');
        /** the color in the middle of the two-sided square, seen from behind, with a one-sided one made after or before */
        const draw = async (materials: readonly [number, number], last: boolean) => {
          const inside = () => square(-1.2, false, true, materials[0]);
          const outside = () => square(1.2, true, false, materials[1]);
          const scene = Scene.create(ctx);
          for (const make of last ? [inside, outside] : [outside, inside]) scene.add(make());
          scene.commit();
          ctx.resources.finalizePrograms(undefined, true);
          let pixels: ArrayLike<number> = [];
          for (let i = 0; i < 3; ++i) {
            renderer.update(camera, scene, createFrame());
            renderer.prepareCull(scene);
            ctx.beginRenderPass(target);
            renderer.setViewport(0, 0, Size, Size);
            renderer.clear(true);
            renderer.renderOpaque(scene.primitives, camera);
            ctx.endRenderPass();
            ctx.flush();
            // the pipelines made (WebGPU's), then drawn
            await ctx.resources.pending.whenReady();
            pixels = await ctx.readRenderTarget(target, 0, 0, Size, Size);
          }
          scene.clear();
          const at = (x: number) =>
            Array.from(pixels).slice((Size * (Size / 2) + x) * 4, (Size * (Size / 2) + x) * 4 + 3);
          return [at(9), at(22)];
        };
        const apart = await draw([getNextMaterialId(), getNextMaterialId()], true);
        // both seen, the inside lit: not the background's color
        expect(apart[0]).not.toEqual(apart[1]);
        const shared = getNextMaterialId();
        expect(await draw([shared, shared], true)).toEqual(apart);
        const other = getNextMaterialId();
        expect(await draw([other, other], false)).toEqual(apart);
      } finally {
        plugin.dispose();
      }
    },
  );
});
