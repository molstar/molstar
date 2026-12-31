/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { Sphere3D } from '@molstar/core/math/geometry';
import { ColorNames } from '@molstar/core/util/color/names';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { ValueCell as Cell } from '@molstar/core/util/value-cell';
import { ValueCell } from '@molstar/core/util/value-cell';
import { Camera } from '../../canvas3d/camera.js';
import { Image } from '../../geo/geometry/image/image.js';
import { createTransform, type TransformData } from '../../geo/geometry/transform-data.js';
import { getAttributeLayout } from '../attribute-layout.js';
import { createRenderObject, type GraphicsRenderObject } from '../render-object.js';
import { createFrame } from '../renderable.js';
import { ImageRenderableSchema } from '../renderable/image.js';
import { MeshSchema } from '../renderable/mesh.js';
import type { RenderableSchema } from '../renderable/schema.js';
import { SpheresSchema } from '../renderable/spheres.js';
import { Renderer } from '../renderer.js';
import { Scene } from '../scene.js';
import { SegmentedArray } from '../segmented-array.js';
import { asWebGPUStorageBuffer } from '../webgpu/compute.js';
import { createWebGPUContext } from '../webgpu/context.js';
import { createMeshObject, createSpheresObject } from './frame-cases.js';
import { createGeometryDevice } from './stub-geometry.js';

const Size = 64;

type Cells = { [k: string]: Cell<any> };
const cellsOf = (object: GraphicsRenderObject) => object.values as unknown as Cells;

interface CaseOptions {
  drawLists: boolean;
  limits?: { maxVertexBuffers: number };
  /** false: not drawn yet */
  drawn?: boolean;
}

/**
 * A scene of `object` on a device with memory: `draw` its opaque pass, `submit` the first component of the attribute
 * `name` at each vertex or instance of each draw submitted, `frame` both
 */
async function createCase(object: GraphicsRenderObject, name: string, options: CaseOptions) {
  const { device, takeDrawn, read } = createGeometryDevice(options.limits);
  const ctx = createWebGPUContext(device, {
    width: Size,
    height: Size,
    // the device probes these by drawing and reading back, which a stub can't: as a GPU has them
    drawsInBundles: true,
    fragDepthInBundles: true,
    viewportOutsideTarget: true,
  });
  const camera = new Camera({ position: Vec3.create(0, 0, 50) });
  camera.viewport = { x: 0, y: 0, width: Size, height: Size };
  camera.update();
  const renderer = Renderer.create(ctx, { drawLists: options.drawLists });
  renderer.setViewport(0, 0, Size, Size);
  const scene = Scene.create(ctx);
  scene.add(object);
  scene.commit();
  const schemas: { [type: string]: RenderableSchema } = {
    image: ImageRenderableSchema,
    mesh: MeshSchema,
    spheres: SpheresSchema,
  };
  // by the item's own layout: the locations its programs declare
  const layout = getAttributeLayout(schemas[object.type]);
  const draw = () => {
    renderer.update(camera, scene, createFrame());
    ctx.beginRenderPass('drawing-buffer');
    renderer.renderOpaque(scene.primitives, camera);
    ctx.endRenderPass();
  };
  const submit = () => {
    ctx.flush();
    return takeDrawn(layout.byName[name].location);
  };
  const frame = () => {
    draw();
    return submit();
  };
  /** frames until its pipelines are ready and, with draw lists, its recording is made and replayed */
  const settle = async () => {
    for (let k = 0; k < 6; ++k) {
      frame();
      await ctx.resources.pending.whenReady();
    }
  };
  if (options.drawn !== false) await settle();
  /** the first `size` bytes of the item's data layer `layer` */
  const readLayer = (layer: string, size: number) => {
    const { buffer, offset } = scene.get(object)!.renderItem.getDataLayer!(layer)!;
    return [...read(asWebGPUStorageBuffer(buffer).getGPUBuffer(), offset * 4, size)];
  };
  return { ctx, draw, submit, frame, settle, readLayer, update: () => scene.update([object], true) };
}

/** `object` as `triangles` triangles of `vertices` vertices whose positions' first components are `x` */
function setTriangles(object: GraphicsRenderObject, triangles: number, x: number, vertices = triangles * 3) {
  const values = cellsOf(object);
  const positions = new Float32Array(vertices * 3);
  for (let i = 0; i < vertices; ++i) positions[i * 3] = x;
  ValueCell.update(values.aPosition, positions);
  if (values.aNormal) ValueCell.update(values.aNormal, new Float32Array(vertices * 3).fill(1));
  if (values.aUv) ValueCell.update(values.aUv, new Float32Array(vertices * 2));
  ValueCell.update(values.aGroup, new values.aGroup.ref.value.constructor(vertices));
  const elements = Uint32Array.from({ length: triangles * 3 }, (_, i) => i % vertices);
  ValueCell.update(values.elements, elements);
  ValueCell.update(values.drawCount, triangles * 3);
  ValueCell.update(values.uVertexCount, vertices);
}

/** `count` transforms with the first element `m00` */
function getTransforms(count: number, m00: number, spacing = 0) {
  const out = new Float32Array(count * 16);
  const m = Mat4();
  for (let i = 0; i < count; ++i) {
    Mat4.fromTranslation(m, Vec3.create(spacing * (i % 5), 0, 0));
    m[0] = m00;
    Mat4.toArray(m, out, i * 16);
  }
  return out;
}

/** `object` as `count` instances, `createTransform`'s cells without a grid */
function setInstances(object: GraphicsRenderObject, count: number, m00: number) {
  const values = cellsOf(object);
  ValueCell.update(values.aTransform, getTransforms(count, m00));
  ValueCell.update(
    values.aInstance,
    Uint32Array.from({ length: count }, (_, i) => i),
  );
  ValueCell.update(values.instanceCount, count);
  ValueCell.update(values.uInstanceCount, count);
}

function createImageObject() {
  const texture = <T extends Uint8Array | Float32Array>(array: T) => ({ width: 1, height: 1, array, flipY: false });
  const image = Image.create(
    texture(new Uint8Array(4)),
    new Float32Array(12),
    texture(new Uint8Array(4)),
    texture(new Float32Array(1)),
    Image.createEmptyTrim(),
    -1,
    undefined,
    true,
  );
  const props = PD.getDefaultValues(Image.Params);
  const values = Image.Utils.createValuesSimple(image, props, ColorNames.orange, 1);
  return createRenderObject('image', values, Image.Utils.createRenderableState(props), -1);
}

const triangles = (x: number, count: number) => new Array<number>(count * 3).fill(x);

for (const [name, drawLists] of [
  ['drawn directly', false],
  ['drawn from draw lists', true],
] as const) {
  describe(`geometry changed between frames on WebGPU, ${name}`, () => {
    it('a mesh is drawn as it was, whole, until its item is updated', async () => {
      const object = createMeshObject(6, 0);
      setTriangles(object, 2, 1);
      const { frame, update, ctx } = await createCase(object, 'aPosition', { drawLists });
      expect(frame()).toEqual([triangles(1, 2)]);
      // more than its ranges hold, fewer, and as many
      for (const [count, x] of [
        [40, 2],
        [3, 3],
        [3, 4],
      ]) {
        const before = frame();
        setTriangles(object, count, x);
        expect(frame()).toEqual(before);
        update();
        expect(frame()).toEqual([triangles(x, count)]);
        expect(frame()).toEqual([triangles(x, count)]);
      }
      ctx.destroy();
    });

    it('attributes sharing a buffer are drawn as they were', async () => {
      const object = createImageObject();
      setTriangles(object, 2, 1);
      const limits = { maxVertexBuffers: 3 };
      const { frame, update, ctx } = await createCase(object, 'aPosition', { drawLists, limits });
      expect(frame()).toEqual([triangles(1, 2)]);
      setTriangles(object, 40, 2);
      expect(frame()).toEqual([triangles(1, 2)]);
      update();
      expect(frame()).toEqual([triangles(2, 40)]);
      ctx.destroy();
    });

    it('spheres are drawn with the transforms, the instance count and the layers they had', async () => {
      const object = createSpheresObject(4, 0);
      setInstances(object, 2, 1);
      const { frame, update, readLayer, ctx } = await createCase(object, 'aTransform', { drawLists });
      expect(frame()).toEqual([[1, 1]]);
      const setSpheres = (x: number) => {
        const cell = cellsOf(object).tPositionGroup;
        ValueCell.update(cell, { ...cell.ref.value, array: new Float32Array(cell.ref.value.array.length).fill(x) });
      };
      const layerOf = (x: number) => [...new Uint8Array(new Float32Array(4).fill(x).buffer)];
      // more instances and fewer
      for (const [count, x] of [
        [5, 2],
        [3, 3],
      ]) {
        const before = frame();
        const layer = readLayer('tPositionGroup', 16);
        setInstances(object, count, x);
        setSpheres(x);
        expect(frame()).toEqual(before);
        expect(readLayer('tPositionGroup', 16)).toEqual(layer);
        update();
        expect(frame()).toEqual([new Array(count).fill(x)]);
        expect(frame()).toEqual([new Array(count).fill(x)]);
        expect(readLayer('tPositionGroup', 16)).toEqual(layerOf(x));
      }
      ctx.destroy();
    });

    it('instances culled by their grid are drawn within the buffers they had', async () => {
      const object = createMeshObject(6, 0);
      const values = cellsOf(object) as unknown as TransformData;
      const place = (count: number, m00: number) =>
        createTransform(getTransforms(count, m00, 1), count, Sphere3D.create(Vec3(), 1), 2, 4, values);
      place(20, 1);
      const { frame, update, ctx } = await createCase(object, 'aTransform', { drawLists });
      const drawnInstances = () => frame().flat();
      expect(drawnInstances()).toEqual(new Array(20).fill(1));
      // a draw of more would read past the buffers, for which a device drops the submission
      place(400, 2);
      expect(drawnInstances()).toEqual(new Array(20).fill(1));
      update();
      expect(drawnInstances()).toEqual(new Array(400).fill(2));
      ctx.destroy();
    });

    it('draws recorded before an update and submitted after it draw what they drew', async () => {
      const object = createMeshObject(6, 0);
      setTriangles(object, 2, 1);
      const { draw, submit, frame, update, ctx } = await createCase(object, 'aPosition', { drawLists });
      // the vertices outgrow their range and the elements don't, then both fit
      for (const [vertices, x] of [
        [60, 2],
        [6, 3],
      ]) {
        const [before] = frame();
        draw();
        setTriangles(object, 2, x, vertices);
        update();
        draw();
        expect(submit()).toEqual([before, triangles(x, 2)]);
        expect(frame()).toEqual([triangles(x, 2)]);
      }
      ctx.destroy();
    });

    it('the parts of a segmented array not changed are kept where its range moves', async () => {
      const object = createMeshObject(6, 0);
      setTriangles(object, 2, 1);
      const values = cellsOf(object);
      const getPart = (x: number) => Float32Array.from({ length: 9 }, (_, i) => (i % 3 === 0 ? x : 0));
      const parts = [1, 2].map((x, i) => ({ array: getPart(x), offset: i * 9, count: 9, bias: 0, version: 0 }));
      ValueCell.update(values.aPosition, SegmentedArray.create(Float32Array, parts));
      const { draw, submit, frame, update, ctx } = await createCase(object, 'aPosition', { drawLists });
      expect(frame()).toEqual([[1, 1, 1, 2, 2, 2]]);
      draw();
      parts[1].array = getPart(3);
      parts[1].version += 1;
      ValueCell.update(values.aPosition, values.aPosition.ref.value);
      update();
      draw();
      expect(submit()).toEqual([
        [1, 1, 1, 2, 2, 2],
        [1, 1, 1, 3, 3, 3],
      ]);
      ctx.destroy();
    });
  });
}

describe('vertex buffers on WebGPU', () => {
  it('are made by a draw, not by an update', async () => {
    const object = createMeshObject(6, 0);
    const { ctx, update } = await createCase(object, 'aPosition', { drawLists: false, drawn: false });
    setTriangles(object, 4, 1);
    update();
    expect(ctx.stats.resourceCounts.attribute).toBe(0);
    ctx.destroy();
  });

  it('are not made of values the item was not updated with: drawn once it is', async () => {
    const object = createMeshObject(6, 0);
    setTriangles(object, 2, 1);
    const { ctx, frame, settle, update } = await createCase(object, 'aPosition', { drawLists: true, drawn: false });
    // the elements are the item's from its creation
    setTriangles(object, 4, 2);
    await settle();
    expect(frame()).toEqual([]);
    update();
    expect(frame()).toEqual([triangles(2, 4)]);
    ctx.destroy();
  });
});
