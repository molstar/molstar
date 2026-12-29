/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { ValueCell } from '@molstar/core/util';
import { packIntToRGBArray } from '@molstar/core/util/number-packing';
import { ColorNames } from '@molstar/core/util/color/names';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { BaseGeometry } from '@molstar/graphics/geo/geometry/base';
import { KernelCode, StorageBufferSpec } from '@molstar/graphics/gl/compute';
import { createRenderObject } from '@molstar/graphics/gl/render-object';
import { UniformSpec } from '@molstar/graphics/gl/renderable/schema';
import { Scene } from '@molstar/graphics/gl/scene';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { Cylinders, CylinderStride } from '@molstar/graphics/geo/geometry/cylinders/cylinders';
import { computePackedBonds } from '@molstar/graphics/gl/compute/packed-bonds';
import { readGpuDataArrays } from '@molstar/graphics/gl/renderable/util';
import { createTargetSticks } from '@molstar/graphics/repr/particles/representation/target/sticks';
import {
  forEachParticlePackedBond,
  type ParticlePackedBonds,
  packParticleBondsSteps,
} from '@molstar/model/model/particles/particle-packed-bonds';
import { ParticleSites } from '@molstar/model/model/particles/particle-list';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

function pack(siteCount: number, bonds: { count: number; a: number[]; b: number[] }): ParticlePackedBonds {
  const steps = packParticleBondsSteps(siteCount, bonds);
  let step = steps.next();
  while (!step.done) step = steps.next();
  return step.value;
}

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

describe.skipIf(!WebGPU.module)('packed bonds on WebGPU', () => {
  it('unpack as on the CPU, and tell the cylinders between their sites', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 });
    try {
      await plugin.init();
      const { graphics } = plugin.canvas3d!;
      const compute = graphics.compute!;

      // sites of any number of bonds, offsets of one to three bytes, more blocks than a workgroup has threads
      const n = 40_000;
      let seed = 7;
      const random = () => (seed = (seed * 16807) % 2147483647) / 2147483647;
      const a: number[] = [];
      const b: number[] = [];
      for (let i = 0; i < n - 1; ++i) {
        for (let k = Math.floor(random() * 7) - 1; k > 0; --k) {
          a.push(i);
          b.push(Math.min(n - 1, i + 1 + Math.floor(random() ** 8 * 30_000)));
        }
      }
      const bonds = pack(n, { count: a.length, a, b });
      const expected = new Uint32Array(bonds.count * 2);
      forEachParticlePackedBond(n, bonds, (i, s, e) => expected.set([s, e], i * 2));
      // written from an offset, what is before and after kept
      const out = compute.createBuffer(expected.byteLength + 32);
      out.write(new Uint32Array(expected.length + 8).fill(7));
      computePackedBonds(compute, n, bonds, out, 16);
      const words = new Uint32Array(await out.readAsync());
      out.destroy();
      expect(Array.from(words.subarray(0, 4))).toEqual([7, 7, 7, 7]);
      expect(Array.from(words.subarray(words.length - 4))).toEqual([7, 7, 7, 7]);
      expect(Buffer.compare(Buffer.from(words.buffer, 16, expected.byteLength), Buffer.from(expected.buffer))).toBe(0);

      // a line of carbons and hydrogens 1.1 Å apart
      const count = 300;
      const data = new Int16Array(count * 4);
      for (let i = 0; i < count; ++i) data.set([i, 0, 0, i % 2], i * 4);
      const sites = ParticleSites.ofQuantized(count, {
        data,
        origin: Vec3.create(5, 6, 7),
        scale: 1.1,
        typeRadii: Float32Array.of(1.7, 1.1),
        typeElements: Uint8Array.of(6, 1),
      });
      const props = { stickSize: 0.5, stickMinPixels: 0.5, sticksUntil: 4, lodPixelSize: 1 } as never;
      const sticks = createTargetSticks({ kind: 'sites', sites }, props, graphics);
      const { shaderData } = sticks;
      expect(sticks.cylinderCount).toBeGreaterThan(0);
      expect(shaderData.dCylinderSites.ref.value).toBe(true);
      expect(sticks.cylinderData.ref.value.array.length).toBe(0);
      // the same object, its data not written again, as only props change
      expect(createTargetSticks({ kind: 'sites', sites }, props, graphics, sticks)).toBe(sticks);
      const { version } = shaderData.cylinders.ref;
      expect(version).toBe(
        createTargetSticks({ kind: 'sites', sites }, props, graphics, sticks).shaderData.cylinders.ref.version,
      );

      // atoms far apart: none
      const apart = ParticleSites.ofQuantized(count, { ...sites.quantized!, data, scale: 9 });
      expect(createTargetSticks({ kind: 'sites', sites: apart }, props, graphics).cylinderCount).toBe(0);

      // read back: the same cylinders in the same order as those made on the CPU for colors by position
      const size = new Uint8Array(8);
      packIntToRGBArray(170, size, 0);
      packIntToRGBArray(110, size, 4);
      const values = {
        tCylinder: sticks.cylinderData,
        tCylinderSites: shaderData.cylinders,
        tSite: shaderData.sites,
        uSiteOrigin: shaderData.uSiteOrigin,
        uSiteScale: shaderData.uSiteScale,
        dCylinderSites: shaderData.dCylinderSites,
        sizeType: ValueCell.create('siteType'),
        tSize: ValueCell.create({ array: size, count: 2 }),
      };
      const read = Cylinders.expandSites(await readGpuDataArrays(values));
      expect(read.dCylinderSites.ref.value).toBe(false);
      const exported = read.tCylinder.ref.value.array;
      const made = sticks.sites!.getData();
      expect(made.length).toBe(sticks.cylinderCount * CylinderStride);
      expect(exported.length).toBe(made.length);
      const groups = [new Int32Array(exported.buffer), new Int32Array(made.buffer)];
      const differ: number[] = [];
      for (let i = 0; i < made.length; ++i) {
        const same = i % CylinderStride === 3 ? groups[0][i] === groups[1][i] : Math.abs(exported[i] - made[i]) < 1e-3;
        if (!same) differ.push(i);
      }
      expect(differ).toEqual([]);
      // from the carbon as thick as the hydrogen, and as many as WebGL draws
      expect(exported[7]).toBeCloseTo(110 / 170, 5);
      expect(createTargetSticks({ kind: 'sites', sites }, props, undefined).cylinderCount).toBe(sticks.cylinderCount);
    } finally {
      plugin.dispose();
    }
  });

  it('are kept where their layer moves before what unpacks them is submitted', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 });
    try {
      await plugin.init();
      const { graphics } = plugin.canvas3d!;
      const compute = graphics.compute!;
      const count = 300;
      const data = new Int16Array(count * 4);
      for (let i = 0; i < count; ++i) data.set([i, 0, 0, 0], i * 4);
      const sites = ParticleSites.ofQuantized(count, {
        data,
        origin: Vec3.create(0, 0, 0),
        scale: 1.4,
        typeRadii: Float32Array.of(1.7),
        typeElements: Uint8Array.of(6),
      });
      const sticks = createTargetSticks(
        { kind: 'sites', sites },
        { stickSize: 0.5, stickMinPixels: 0.5, sticksUntil: 4, lodPixelSize: 1 } as never,
        graphics,
      );
      expect(sticks.cylinderCount).toBe(count - 1);
      const simple = BaseGeometry.createSimple(ColorNames.orange as never, 1);
      const props = PD.getDefaultValues(Cylinders.Params);
      const values = Cylinders.Utils.createValues(
        sticks,
        simple.transform,
        simple.locationIterator,
        simple.theme,
        props,
      );
      const scene = Scene.create(graphics);
      scene.add(createRenderObject('cylinders', values, Cylinders.Utils.createRenderableState(props), -1));
      scene.commit();
      const item = scene.renderables[0].renderItem;
      // the layers' page outgrown in the same task: the unpacked bonds copied, not written again
      const grown = new Int16Array(count * 4 * 64);
      grown.set(data);
      ValueCell.update(values.tSite, { array: grown, count: count * 64 });
      item.update();

      const read = async (name: string, words: number) => {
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
      };

      const words = new Uint32Array(await read('tCylinderSites', (count - 1) * 2));
      expect(Array.from(words)).toEqual(Array.from({ length: (count - 1) * 2 }, (_, i) => (i + 1) >> 1));
    } finally {
      plugin.dispose();
    }
  });
});
