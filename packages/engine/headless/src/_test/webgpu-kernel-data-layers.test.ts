/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { ValueCell } from '@molstar/core/util';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ColorNames } from '@molstar/core/util/color/names';
import { Spheres } from '@molstar/graphics/geo/geometry/spheres/spheres';
import { BaseGeometry } from '@molstar/graphics/geo/geometry/base';
import { createRenderObject } from '@molstar/graphics/gl/render-object';
import { Scene } from '@molstar/graphics/gl/scene';
import { KernelCode, StorageBufferSpec } from '@molstar/graphics/gl/compute';
import { TextureChanges } from '@molstar/graphics/gl/renderable/texture-changes';
import { UniformSpec } from '@molstar/graphics/gl/renderable/schema';
import { createDataArray } from '@molstar/graphics/gl/renderable/util';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { GraphicsRenderItem } from '@molstar/graphics/gl/render-item';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

const CopySchema = {
  uOffset: UniformSpec('i'),
  uCount: UniformSpec('i'),
  page: StorageBufferSpec('u32', 'read'),
  out: StorageBufferSpec('u32', 'read-write'),
};

/** copies `uCount` words of `page` from `uOffset` on into `out` */
const CopyKernel = KernelCode('test-copy-data-layer', [64], {
  wgsl: /* wgsl */ `
@compute @workgroup_size(WorkgroupSizeX)
fn main(@builtin(global_invocation_id) gid: vec3u) {
    if (gid.x >= u32(uParams.uCount)) { return; }
    out[gid.x] = page[u32(uParams.uOffset) + gid.x];
}
`,
});

/** three spheres drawn by an item of their own: their values and the item */
function createSpheres(graphics: GraphicsContext) {
  const centers = new Float32Array([0, 0, 0, 1.5, -2, 0.25, -3, 4, 5]);
  const spheres = Spheres.create(centers, new Float32Array([0, 1, 2]), 3);
  const props = PD.getDefaultValues(Spheres.Params);
  const simple = BaseGeometry.createSimple(ColorNames.orange as never, 1);
  const values = Spheres.Utils.createValues(spheres, simple.transform, simple.locationIterator, simple.theme, props);
  const scene = Scene.create(graphics);
  scene.add(createRenderObject('spheres', values, Spheres.Utils.createRenderableState(props), -1));
  scene.commit();
  return { values, item: scene.renderables[0].renderItem };
}

/** the first `words` words of `item`'s layer `name`, as a kernel reads them */
async function readLayer(graphics: GraphicsContext, item: GraphicsRenderItem, name: string, words: number) {
  const compute = graphics.compute!;
  const layer = item.getDataLayer!(name)!;
  expect(layer).toBeDefined();
  const out = compute.createBuffer(words * 4);
  const kernel = compute.createKernel(CopyKernel, CopySchema, {
    uOffset: ValueCell.create(layer.offset),
    uCount: ValueCell.create(words),
    page: ValueCell.create(layer.buffer),
    out: ValueCell.create(out),
  });
  compute.beginComputePass({ label: 'copy' });
  kernel.dispatch(Math.ceil(words / 64));
  compute.endComputePass();
  const data = await out.readAsync();
  kernel.destroy();
  out.destroy();
  return data;
}

// kernels read a render item's data layers where its programs do: the item's page, from the layer's word offset
describe.skipIf(!WebGPU.module)('data layers as kernel bindings on WebGPU', () => {
  it('read the positions and sizes the item draws with', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 });
    try {
      await plugin.init();
      const graphics = plugin.canvas3d!.graphics;
      const { values, item } = createSpheres(graphics);
      const read = (name: string, words: number) => readLayer(graphics, item, name, words);

      // a vec4 per sphere: the center and the group
      const positions = new Float32Array(await read('tPositionGroup', 3 * 4));
      expect(Array.from(positions)).toEqual(Array.from(values.tPositionGroup.ref.value.array.subarray(0, 12)));
      // a word per element: the packed size of the instance (one)
      const sizes = new Uint8Array(await read('tSize', 1));
      expect(Array.from(sizes)).toEqual(Array.from(values.tSize.ref.value.array.subarray(0, 4)));

      expect(item.getDataLayer!('tCylinder')).toBeUndefined();
      // the renderer's: not the kernels' to write
      expect(() => item.getDataLayer!('tPositionGroup')!.buffer.write(new Uint32Array(1))).toThrow();
      expect(graphics.takeErrors?.() ?? []).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });

  it('have room to grow once: none of the item where the elements have their own (`DataArray.hasRoom`)', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 });
    try {
      await plugin.init();
      const graphics = plugin.canvas3d!.graphics;
      const { values, item } = createSpheres(graphics);
      const { tMarker, tPositionGroup } = values;
      const held = () => graphics.resources.getByteCounts().texture;
      const made = held();
      const first = { ...createDataArray(4096, 1, Uint8Array), hasRoom: true };
      for (let i = 0; i < first.count; ++i) first.array[i] = i % 251;
      // of the one element (a slot of 16 bytes) it was made with
      ValueCell.update(tMarker, first);
      item.update();
      expect(held() - made).toBe(4096 - 16);

      // grown: what it held kept, what is told changed alone written (the rest of the array none of the GPU's)
      TextureChanges.grow(tMarker, 8192, 1, [4096, 4100]);
      const { array } = tMarker.ref.value;
      array.set([9, 8, 7, 6], 4096);
      array[4] = 99;
      item.update();
      expect(held() - made).toBe(8192 - 16);
      const markers = new Uint8Array(await readLayer(graphics, item, 'tMarker', 1025));
      expect(Array.from(markers)).toEqual([...first.array, 9, 8, 7, 6]);
      const positions = new Float32Array(await readLayer(graphics, item, 'tPositionGroup', 3 * 4));
      expect(Array.from(positions)).toEqual(Array.from(tPositionGroup.ref.value.array.subarray(0, 12)));

      // one with none of its own: half again
      ValueCell.update(tMarker, createDataArray(16384, 1, Uint8Array));
      item.update();
      expect(held() - made).toBe(1.5 * 16384 - 16);
      expect(graphics.takeErrors?.() ?? []).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });
});
