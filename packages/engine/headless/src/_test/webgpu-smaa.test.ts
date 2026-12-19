/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// @module-tag medium

import { describe, expect, it } from 'vitest';
import type { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Canvas3D, PartialCanvas3DProps } from '@molstar/graphics/canvas3d/canvas3d';
import { CasParams, SmaaParams } from '@molstar/graphics/canvas3d/passes/params';
import type { WebGPUContext } from '@molstar/graphics/gl/contexts/webgpu';
import { BufferUsage, MapMode, TextureUsage } from '@molstar/graphics/gl/webgpu/constants';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { WebGPU } from './webgpu-module.js';

/** a grid of atoms */
const Pdb = `${Array.from({ length: 24 }, (_, i) => {
  const f = (v: number) => v.toFixed(3).padStart(8);
  const serial = String(i + 1).padStart(5);
  const residue = String(i + 1).padStart(4);
  const [x, y, z] = [(i % 4) * 2.5, Math.floor(i / 4) * 2.5, (i % 3) * 1.5];
  return `ATOM  ${serial}  CA  ALA A${residue}    ${f(x)}${f(y)}${f(z)}  1.00  0.00           C`;
}).join('\n')}\nEND\n`;

// 64 texels of 4 bytes: rows of 256 bytes, as buffer copies align them
const Size = 64;

async function readTexture(graphics: WebGPUContext, texture: GPUTexture) {
  const { device } = graphics;
  const buffer = device.createBuffer({ size: Size * Size * 4, usage: BufferUsage.COPY_DST | BufferUsage.MAP_READ });
  const encoder = device.createCommandEncoder();
  encoder.copyTextureToBuffer({ texture }, { buffer, bytesPerRow: Size * 4 }, [Size, Size]);
  device.queue.submit([encoder.finish()]);
  await buffer.mapAsync(MapMode.READ);
  const bytes = Array.from(new Uint8Array(buffer.getMappedRange().slice(0)));
  buffer.destroy();
  return bytes;
}

describe.skipIf(!WebGPU.module)('SMAA on WebGPU in Node', () => {
  it('draws, its lookup images decoded without an image element: edges smoothed, the same frame again, sharpening after it', {
    tags: ['medium'],
    timeout: 120_000,
  }, async () => {
    const plugin = await HeadlessPluginContext.create(
      { webgpu: WebGPU.module! },
      DefaultPluginSpec(),
      { width: Size, height: Size },
      { backend: 'webgpu' },
    );
    let texture: GPUTexture | undefined;
    try {
      await plugin.init();
      const data = await plugin.builders.data.rawData({ data: Pdb, label: 'test' });
      const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
      const model = await plugin.builders.structure.createModel(trajectory);
      const structure = await plugin.builders.structure.createStructure(model);
      await plugin.builders.structure.representation.addRepresentation(structure, { type: 'spacefill' });
      const canvas = plugin.canvas3d as Canvas3D;
      const graphics = canvas.graphics as WebGPUContext;
      texture = graphics.device.createTexture({
        size: [Size, Size],
        format: 'rgba8unorm',
        usage: TextureUsage.RENDER_ATTACHMENT | TextureUsage.COPY_SRC,
      });
      canvas.setOutput(graphics.wrapTarget({ color: texture }));
      canvas.setProps({ multiSample: { ...canvas.props.multiSample, mode: 'off' }, hiZ: { enabled: false } });
      canvas.requestCameraReset({ durationMs: 0 });

      let time = 1000;
      const frame = async () => {
        time += 16;
        canvas.tick(time as now.Timestamp, { manualDraw: true, isSynchronous: true });
        const drew = canvas.renderView({ force: true, isSynchronous: true });
        await graphics.resources.pending.whenReady();
        return drew;
      };
      /** `props` set, and frames until one is drawn with them (frames wait while their programs compile) */
      const set = async (props: PartialCanvas3DProps) => {
        canvas.setProps(props);
        for (let i = 0; i < 100 && !(await frame()); ++i) await graphics.resources.pending.whenReady();
        // and one after the lookup images loaded (tracked as pending work)
        await frame();
      };
      const image = () => readTexture(graphics, texture!);
      const antialiasing = (name: 'off' | 'smaa'): PartialCanvas3DProps => ({
        postprocessing: {
          ...canvas.props.postprocessing,
          antialiasing: name === 'off' ? { name, params: {} } : { name, params: PD.getDefaultValues(SmaaParams) },
        },
      });

      await set(antialiasing('off'));
      const off = await image();
      await set(antialiasing('smaa'));
      const smaa = await image();
      expect(smaa).not.toEqual(off);
      await frame();
      expect(await image()).toEqual(smaa);
      expect(canvas.props.postprocessing.antialiasing.name).toBe('smaa');
      // sharpening after it (its own stage): drawn too
      await set({
        postprocessing: {
          ...canvas.props.postprocessing,
          sharpening: { name: 'on', params: { ...PD.getDefaultValues(CasParams), sharpness: 1 } },
        },
      });
      expect(await image()).not.toEqual(smaa);
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      texture?.destroy();
      plugin.dispose();
    }
  });
});
