/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Canvas3DProps } from '@molstar/graphics/canvas3d/canvas3d';
import { CasParams } from '@molstar/graphics/canvas3d/passes/cas';
import { DofParams } from '@molstar/graphics/canvas3d/passes/dof';
import { OutlineParams } from '@molstar/graphics/canvas3d/passes/outline';
import { SsaoParams } from '@molstar/graphics/canvas3d/passes/ssao';
import type { WebGPUContext } from '@molstar/graphics/gl/contexts/webgpu';
import { BufferUsage, MapMode, TextureUsage } from '@molstar/graphics/gl/webgpu/constants';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { WebGPU } from './webgpu-module.js';

/** two chains of a grid of atoms, side by side: an object each */
const TwoChainsPdb = `${Array.from({ length: 48 }, (_, i) => {
  const f = (v: number) => v.toFixed(3).padStart(8);
  const serial = String(i + 1).padStart(5);
  const chain = i < 24 ? 'A' : 'B';
  const residue = String((i % 24) + 1).padStart(4);
  const [x, y, z] = [(i % 4) * 2.5 + (i < 24 ? 0 : 12), (Math.floor(i / 4) % 6) * 2.5, (i % 3) * 1.5];
  return `ATOM  ${serial}  CA  ALA ${chain}${residue}    ${f(x)}${f(y)}${f(z)}  1.00  0.00           C`;
}).join('\n')}\nEND\n`;

// 64 texels of 4 bytes: rows of 256 bytes, as buffer copies align them
const Size = 64;

/** The rows of `texture` (rgba8, `Size` square), top to bottom */
async function readTexture(graphics: WebGPUContext, texture: GPUTexture) {
  const { device } = graphics;
  const buffer = device.createBuffer({ size: Size * Size * 4, usage: BufferUsage.COPY_DST | BufferUsage.MAP_READ });
  const encoder = device.createCommandEncoder();
  encoder.copyTextureToBuffer({ texture }, { buffer, bytesPerRow: Size * 4 }, [Size, Size]);
  device.queue.submit([encoder.finish()]);
  await buffer.mapAsync(MapMode.READ);
  const bytes = new Uint8Array(buffer.getMappedRange().slice(0));
  buffer.destroy();
  return bytes;
}

/** the bytes differing between `a` and `b`, and the largest difference */
function compare(a: Uint8Array, b: Uint8Array) {
  let differ = 0;
  let max = 0;
  for (let i = 0; i < a.length; ++i) {
    const d = Math.abs(a[i] - b[i]);
    if (d > 0) differ += 1;
    if (d > max) max = d;
  }
  return { differ, max };
}

/** A canvas with two chains as spacefill, `props` set, its frames drawn into a texture of the caller's */
async function setup(props: (p: Canvas3DProps) => Partial<Canvas3DProps> = () => ({})) {
  const plugin = await HeadlessPluginContext.create(
    { webgpu: WebGPU.module! },
    DefaultPluginSpec(),
    { width: Size, height: Size },
    { backend: 'webgpu' },
  );
  // Node has no `ImageData`; the setup restores stubbed globals after the file
  if (typeof ImageData === 'undefined') {
    vi.stubGlobal(
      'ImageData',
      class {
        constructor(
          readonly data: Uint8ClampedArray,
          readonly width: number,
          readonly height: number,
        ) {}
      },
    );
  }
  await plugin.init();
  const data = await plugin.builders.data.rawData({ data: TwoChainsPdb, label: 'test' });
  const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
  const model = await plugin.builders.structure.createModel(trajectory);
  const structure = await plugin.builders.structure.createStructure(model);
  await plugin.builders.structure.representation.addRepresentation(structure, { type: 'spacefill' });
  const canvas = plugin.canvas3d!;
  canvas.setProps(props(canvas.props));
  const graphics = canvas.graphics as WebGPUContext;
  const texture = graphics.device.createTexture({
    size: [Size, Size],
    format: 'rgba8unorm',
    usage: TextureUsage.RENDER_ATTACHMENT | TextureUsage.COPY_SRC,
  });
  canvas.setOutput(graphics.wrapTarget({ color: texture }));
  canvas.commit(true);
  let time = now();
  const tick = () => {
    canvas.requestDraw();
    canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
  };
  /** frames until the pipelines are compiled, then one: its image */
  const frame = async () => {
    for (let i = 0; i < 3; ++i) {
      tick();
      await graphics.resources.pending.whenReady();
    }
    tick();
    return readTexture(graphics, texture);
  };
  /** the same frame recorded into an encoder of the caller's, submitted by it */
  const callerFrame = async () => {
    const encoder = graphics.device.createCommandEncoder();
    graphics.beginFrame({ encoder });
    tick();
    graphics.endFrame();
    graphics.device.queue.submit([encoder.finish()]);
    return readTexture(graphics, texture);
  };
  const dispose = () => {
    texture.destroy();
    plugin.dispose();
  };
  return { graphics, frame, callerFrame, dispose };
}

const Configs: [string, (p: Canvas3DProps) => Partial<Canvas3DProps>][] = [
  ['without multi-sampling', (p) => ({ multiSample: { ...p.multiSample, mode: 'off' } })],
  [
    'multi-sampled, with post-processing',
    (p) => ({
      multiSample: { ...p.multiSample, mode: 'on', sampleLevel: 2 },
      postprocessing: {
        ...p.postprocessing,
        occlusion: { name: 'on', params: PD.getDefaultValues(SsaoParams) },
        outline: { name: 'on', params: PD.getDefaultValues(OutlineParams) },
        dof: { name: 'on', params: PD.getDefaultValues(DofParams) },
        sharpening: { name: 'on', params: PD.getDefaultValues(CasParams) },
      },
    }),
  ],
  [
    'under illumination, multi-sampled',
    (p) => ({
      illumination: { ...p.illumination, enabled: true, maxIterations: 1 },
      multiSample: { ...p.multiSample, mode: 'on', sampleLevel: 2 },
    }),
  ],
  // the pyramid read back in the frame
  ['with Hi-Z culling on the CPU', (p) => ({ hiZ: { ...p.hiZ, enabled: true, gpu: false } })],
];

describe.skipIf(!WebGPU.module)('a frame scope on WebGPU', () => {
  for (const [name, props] of Configs) {
    it(`records a frame into a caller's encoder as the context submits it: ${name}`, { timeout: 60_000 }, async () => {
      const { graphics, frame, callerFrame, dispose } = await setup(props);
      try {
        const own = await frame();
        const caller = await callerFrame();
        expect(graphics.takeErrors()).toEqual([]);
        expect(compare(own, caller)).toEqual({ differ: 0, max: 0 });
        // the context's own frames after it
        expect(compare(own, await frame())).toEqual({ differ: 0, max: 0 });
        expect(graphics.takeErrors()).toEqual([]);
      } finally {
        dispose();
      }
    });
  }

  it("reads what the caller's frame drew, mapped once the context is used again", { timeout: 60_000 }, async () => {
    const { graphics, dispose } = await setup();
    try {
      const { device } = graphics;
      const target = graphics.createRenderTarget(4, 4);
      graphics.beginRenderPass(target, { clear: { color: [1, 0, 0, 1] } });
      graphics.flush();

      // a texture read: the target cleared to blue in the caller's frame, red before
      const reader = graphics.createTextureReader();
      const pixels = new Uint8Array(4 * 4 * 4);
      // a storage buffer read: [1, 2, 3, 4] copied over [9, 9, 9, 9] in the caller's frame
      const a = graphics.compute!.createBuffer(16);
      const b = graphics.compute!.createBuffer(16);
      a.write(new Uint32Array([1, 2, 3, 4]));
      b.write(new Uint32Array([9, 9, 9, 9]));
      graphics.flush();

      const encoder = device.createCommandEncoder();
      graphics.beginFrame({ encoder });
      graphics.beginRenderPass(target, { clear: { color: [0, 0, 1, 1] } });
      reader.start([target.texture], 0, 0, 4, 4);
      a.copyTo(b);
      const read = b.readAsync();
      // released in the frame: destroyed once the caller submitted
      const released = graphics.createRenderTarget(4, 4);
      graphics.beginRenderPass(released, { clear: { color: [0, 1, 0, 1] } });
      released.destroy();
      graphics.endFrame();
      device.queue.submit([encoder.finish()]);
      await device.queue.onSubmittedWorkDone();
      // not mapped before the context knows the encoder submitted
      expect(reader.check([pixels])).toBe('pending');

      graphics.beginFrame();
      graphics.endFrame();
      expect(new Uint32Array(await read)).toEqual(new Uint32Array([1, 2, 3, 4]));
      for (let i = 0; i < 50 && reader.check([pixels]) === 'pending'; ++i) {
        await device.queue.onSubmittedWorkDone();
        await new Promise((r) => setTimeout(r, 1));
      }
      expect(Array.from(pixels.subarray(0, 4))).toEqual([0, 0, 255, 255]);
      expect(graphics.takeErrors()).toEqual([]);
      reader.dispose();
      a.destroy();
      b.destroy();
      target.destroy();
    } finally {
      dispose();
    }
  });

  it("throws on awaited reads inside a caller's frame, and on scopes nested or not open", async () => {
    const { graphics, dispose } = await setup();
    try {
      const encoder = graphics.device.createCommandEncoder();
      graphics.beginFrame({ encoder });
      expect(() => graphics.beginFrame()).toThrow(/open/);
      await expect(graphics.waitForGpuCommandsComplete()).rejects.toThrow(/caller's encoder/);
      const target = graphics.createRenderTarget(4, 4);
      await expect(graphics.readRenderTarget(target, 0, 0, 4, 4)).rejects.toThrow(/caller's encoder/);
      graphics.endFrame();
      graphics.device.queue.submit([encoder.finish()]);
      expect(() => graphics.endFrame()).toThrow(/no frame scope/);
      // a scope of the context's own: it submits
      graphics.beginFrame();
      graphics.endFrame();
      await graphics.waitForGpuCommandsComplete();
      // an error inside a scope, a pass open: ended in a finally, the next scope opens
      expect(() => {
        graphics.beginFrame();
        try {
          graphics.beginRenderPass(target, { label: 'interrupted' });
          throw new Error('the host failed');
        } finally {
          graphics.endFrame();
        }
      }).toThrow(/the host failed/);
      graphics.beginFrame();
      graphics.endFrame();
      await graphics.waitForGpuCommandsComplete();
      target.destroy();
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  });
});
