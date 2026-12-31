/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { Interval } from '@molstar/core/data/int/interval';
import { Sphere3D } from '@molstar/core/math/geometry/primitives/sphere3d';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { ColorNames } from '@molstar/core/util/color/names';
import { MarkerAction } from '@molstar/core/util/marker-action';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { Camera } from '@molstar/graphics/canvas3d/camera';
import { Viewport } from '@molstar/graphics/canvas3d/camera/util';
import { BaseGeometry } from '@molstar/graphics/geo/geometry/base';
import { addSphere } from '@molstar/graphics/geo/geometry/mesh/builder/sphere';
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { MeshBuilder } from '@molstar/graphics/geo/geometry/mesh/mesh-builder';
import { createTransform } from '@molstar/graphics/geo/geometry/transform-data';
import { createMergedRenderObject, createRenderObject } from '@molstar/graphics/gl/render-object';
import { createFrame } from '@molstar/graphics/gl/renderable';
import { Renderer } from '@molstar/graphics/gl/renderer';
import { Scene } from '@molstar/graphics/gl/scene';
import { Visual } from '@molstar/graphics/repr/visual';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

const Size = 96;
const Copies = 37;

/** a solid sphere in a row of copies along x, 14 apart */
function createRow(y: number, z: number, copies = Copies) {
  const state = MeshBuilder.createState();
  state.currentGroup = 0;
  addSphere(state, Vec3.origin, 6, 2);
  const transforms = new Float32Array(copies * 16);
  for (let i = 0; i < copies; ++i) {
    Mat4.toArray(Mat4.fromTranslation(Mat4(), Vec3.create((i - (copies >> 1)) * 14, y, z)), transforms, i * 16);
  }
  const props = {
    ...PD.getDefaultValues(Mesh.Params),
    cellSize: 8,
    batchSize: 32,
    solidInterior: true,
  } as PD.Values<Mesh.Params>;
  const transform = createTransform(transforms, copies, Sphere3D.create(Vec3(), 6), props.cellSize, props.batchSize);
  const simple = BaseGeometry.createSimple(ColorNames.orange, 1, transform);
  const values = Mesh.Utils.createValues(
    MeshBuilder.getMesh(state),
    simple.transform,
    simple.locationIterator,
    simple.theme,
    props,
  );
  return createRenderObject('mesh', values, Mesh.Utils.createRenderableState(props), -1);
}

describe.skipIf(!WebGPU.module)('caps of an object culled on the GPU, by draw lists, on WebGPU', () => {
  let plugin: Awaited<ReturnType<typeof createWebGPUPlugin>>;
  beforeAll(async () => {
    plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
    await plugin.init();
  });
  afterAll(() => plugin?.dispose());

  /** draws `scene` with the near plane through the spheres at z = 0, looking at them at `x` */
  async function createView(scene: Scene, drawLists: boolean, passes: ('opaque' | 'depth' | 'markingMask')[]) {
    const graphics = plugin.canvas3d!.graphics;
    const target = graphics.createRenderTarget(Size, Size, 'depth-stencil');
    const camera = new Camera();
    Viewport.set(camera.viewport, 0, 0, Size, Size);
    const renderer = Renderer.create(graphics, { sphereRaster: 'off', drawLists } as never);
    renderer.setViewport(0, 0, Size, Size);
    for (const name of passes) {
      await graphics.resources.preparePipelines(
        renderer.collect({ name } as never, scene, graphics.describeTarget(target)),
      );
    }
    /** `prepare`: culled on the GPU */
    const look = (x: number, prepare = true) => {
      camera.setState(
        {
          position: Vec3.create(x, 0, 100),
          target: Vec3.create(x, 0, 0),
          up: Vec3.create(0, 1, 0),
          radius: 0.5,
          radiusMax: 1000,
          clipFar: false,
        },
        0,
      );
      camera.update();
      renderer.update(camera, scene, createFrame());
      if (prepare) renderer.prepareCull(scene, false);
      graphics.beginRenderPass(target);
      renderer.clear(true);
    };
    const read = async () => {
      graphics.flush();
      const data = Array.from(await graphics.readRenderTarget(target, 0, 0, Size, Size));
      await graphics.resources.pending.whenReady();
      return data;
    };
    return { renderer, camera, look, read };
  }

  it('draws the caps of the marked copies as the camera moves', async () => {
    const graphics = plugin.canvas3d!.graphics;
    const scene = Scene.create(graphics);
    const row = createRow(0, 0);
    const merged = createMergedRenderObject([row], { gpuCulling: true });
    scene.add(merged);
    scene.commit();
    // the copy at x = 0
    Visual.mark(row, { kind: 'test' } as never, MarkerAction.Highlight, (_, apply) => apply(Interval.ofBounds(18, 19)));
    scene.update([merged], true);
    // from beside it to it
    const path = [-90, -70, -50, -40, -30, -10, 0];
    const draw = async (drawLists: boolean) => {
      const { renderer, camera, look, read } = await createView(scene, drawLists, ['markingMask']);
      const frame = async (x: number) => {
        look(x);
        renderer.renderMarkingMask(scene, camera, null);
        return read();
      };
      // compiled and recorded, the GPU's counts read
      for (let i = 0; i < 12; ++i) await frame(path[0]);
      const masks: number[][] = [];
      for (const x of path) masks.push(await frame(x));
      renderer.dispose();
      return masks;
    };
    const direct = await draw(false);
    expect(direct[path.length - 1]).not.toEqual(direct[0]);
    const listed = await draw(true);
    for (let i = 0; i < path.length; ++i) expect(listed[i], `at ${path[i]}`).toEqual(direct[i]);
    expect(graphics.takeErrors()).toEqual([]);
    scene.clear();
  }, 60_000);

  it('draws the caps after a view culled otherwise, another object changed', {
    tags: ['medium'],
    timeout: 60_000,
  }, async () => {
    const graphics = plugin.canvas3d!.graphics;
    const scene = Scene.create(graphics);
    // the second row not cut: the first's segments alone are the cap's while the CPU culls
    scene.add(createMergedRenderObject([createRow(0, 0), createRow(14, -600)], { gpuCulling: true }));
    // enough objects for chunks of their own
    const others = Array.from({ length: 90 }, (_, i) => createRow(-10 - (i % 20), 0, 1));
    for (const o of others) scene.add(o);
    scene.commit();
    const { renderer, camera, look, read } = await createView(scene, true, ['opaque', 'depth']);
    const frame = async () => {
      look(0);
      renderer.renderOpaque(scene, camera);
      return read();
    };
    for (let i = 0; i < 14; ++i) await frame();
    for (const k of [75, 89]) {
      // of the CPU's lists: not prepared for the GPU's cull
      look(30, false);
      renderer.renderDepth(scene, camera);
      await read();
      others[k].state.visible = false;
      scene.update([others[k]], false);
      scene.syncVisibility();
      const first = await frame();
      expect(first).toEqual(await frame());
      for (let i = 0; i < 8; ++i) await frame();
    }
    expect(graphics.takeErrors()).toEqual([]);
    renderer.dispose();
    scene.clear();
  });
});
