/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { now } from '@molstar/core/util/now';
import { MarkerAction } from '@molstar/core/util/marker-action';
import type { Canvas3DProps } from '@molstar/graphics/canvas3d/canvas3d';
import type { ViewPlan } from '@molstar/graphics/canvas3d/passes/draw';
import type { ScreenEffect } from '@molstar/graphics/canvas3d/effects/effect';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { WebGPUContext } from '@molstar/graphics/gl/contexts/webgpu';
import { BufferUsage, MapMode, TextureUsage } from '@molstar/graphics/gl/webgpu/constants';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { createWebGPUPlugin } from './webgpu-plugin.js';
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

/**
 * A canvas with two chains as spacefill, `props` set; `frame` draws one and reads where it went (the drawing buffer, or
 * a wrapped texture once `toTexture` is called)
 */
async function setup(props: (p: Canvas3DProps) => Partial<Canvas3DProps>, own = false) {
  // the worker's context unless `own` (a test that loses its device)
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size }, { own });
  // Node has no `ImageData` (`readDrawingBuffer` returns one); the setup restores stubbed globals after the file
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
  let texture: GPUTexture | undefined;
  let time = now();
  const frame = async () => {
    for (let i = 0; i < 3; ++i) {
      canvas.requestDraw();
      canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
      await graphics.resources.pending.whenReady();
    }
    if (texture) return readTexture(graphics, texture);
    return new Uint8Array((await graphics.readDrawingBuffer()).data);
  };
  const toTexture = () => {
    texture = graphics.device.createTexture({
      size: [Size, Size],
      format: 'rgba8unorm',
      usage: TextureUsage.RENDER_ATTACHMENT | TextureUsage.COPY_SRC,
    });
    canvas.setOutput(graphics.wrapTarget({ color: texture }));
  };
  canvas.commit(true);
  const dispose = () => {
    texture?.destroy();
    plugin.dispose();
  };
  return { plugin, canvas, graphics, frame, toTexture, dispose };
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

/** pixels other than the background (the first pixel's) */
function countForeground(bytes: Uint8Array) {
  let count = 0;
  for (let i = 0; i < bytes.length; i += 4) {
    if (bytes[i] !== bytes[0] || bytes[i + 1] !== bytes[1] || bytes[i + 2] !== bytes[2]) count += 1;
  }
  return count;
}

describe.skipIf(!WebGPU.module)('frames drawn into a wrapped texture on WebGPU', () => {
  it('draw what the drawing buffer gets, without multi-sampling and with it', { timeout: 60_000 }, async () => {
    for (const mode of ['off', 'on'] as const) {
      const { canvas, graphics, frame, toTexture, dispose } = await setup((p) => ({
        multiSample: { ...p.multiSample, mode },
      }));
      try {
        const drawingBuffer = await frame();
        expect(countForeground(drawingBuffer)).toBeGreaterThan(200);
        toTexture();
        expect(canvas.output).not.toBe('drawing-buffer');
        const texture = await frame();
        expect(graphics.takeErrors()).toEqual([]);
        expect(compare(drawingBuffer, texture), `multi-sampling ${mode}`).toEqual({ differ: 0, max: 0 });
      } finally {
        dispose();
      }
    }
  });

  it('get marking and its redraws, as the drawing buffer does', { timeout: 60_000 }, async () => {
    const { canvas, graphics, frame, toTexture, dispose } = await setup((p) => ({
      multiSample: { ...p.multiSample, mode: 'off' },
      marking: { ...p.marking, enabled: true },
    }));
    try {
      const unmarked = await frame();
      const objects = canvas.getRenderObjects().filter((o) => o.state.visible);
      canvas.mark(canvas.getLoci({ objectId: objects[0].id, instanceId: 0, groupId: 0 }), MarkerAction.Select);
      const drawingBuffer = await frame();
      expect(compare(unmarked, drawingBuffer).differ).toBeGreaterThan(0);
      toTexture();
      const texture = await frame();
      expect(compare(drawingBuffer, texture)).toEqual({ differ: 0, max: 0 });
      // the marks changed alone: marking redrawn over the last image, into the texture
      canvas.mark(canvas.getLoci({ objectId: objects[0].id, instanceId: 0, groupId: 0 }), MarkerAction.Deselect);
      const redrawn = await frame();
      expect(graphics.takeErrors()).toEqual([]);
      expect(compare(unmarked, redrawn)).toEqual({ differ: 0, max: 0 });
    } finally {
      dispose();
    }
  });

  it("antialias marking's mask with an antialias effect not built in, the built-in one off", {
    timeout: 60_000,
  }, async () => {
    const { plugin, canvas, graphics, frame, toTexture, dispose } = await setup((p) => ({
      multiSample: { ...p.multiSample, mode: 'off' },
      marking: { ...p.marking, enabled: true },
      postprocessing: { ...p.postprocessing, antialiasing: { name: 'off', params: {} } },
    }));
    // what the effect was given: the mask has no products (the scene's chain has the depth)
    const inputs: boolean[] = [];
    const Smooth: ScreenEffect = {
      id: 'smooth',
      param: PD.Boolean(true),
      stage: 'antialias',
      order: 0,
      reads: [],
      programs: [],
      isEnabled: (on: boolean) => on,
      create: () => ({
        plan(_b, io) {
          inputs.push(!!io.products.get('depth'));
        },
        setSize() {},
        getByteCount: () => 0,
        dispose() {},
      }),
    };
    plugin.canvas3dEffects.add(Smooth);
    try {
      canvas.setProps((p) => ({ postprocessing: { ...p.postprocessing, smooth: true } as never }));
      toTexture();
      await frame();
      const objects = canvas.getRenderObjects().filter((o) => o.state.visible);
      canvas.mark(canvas.getLoci({ objectId: objects[0].id, instanceId: 0, groupId: 0 }), MarkerAction.Select);
      inputs.length = 0;
      await frame();
      expect(inputs).toContain(true);
      // the mask's
      expect(inputs).toContain(false);
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      plugin.canvas3dEffects.remove(Smooth);
      dispose();
    }
  });

  it("draw the scene again after a host's frame without marking: marking not redrawn over an older image", {
    timeout: 60_000,
  }, async () => {
    const { canvas, graphics, frame, toTexture, dispose } = await setup((p) => ({
      multiSample: { ...p.multiSample, mode: 'off' },
      marking: { ...p.marking, enabled: true },
    }));
    // the default frame of the parts, marking left out (the caller's or none): the image copied into the texture
    const unmarked: ViewPlan = (b, view, props, draw) => {
      const spec = draw.planFrame(view, props, { skipMarking: true });
      const target = draw.planScene(b, view, spec, props);
      draw.planHelpers(b, view, spec, target);
      const image = draw.planOutput(b, view, spec, props);
      draw.planAfterChain(b, view, image);
      draw.presentMarking(b, view, spec, props, image);
    };
    try {
      toTexture();
      await frame();
      const objects = canvas.getRenderObjects().filter((o) => o.state.visible);
      const loci = canvas.getLoci({ objectId: objects[0].id, instanceId: 0, groupId: 0 });
      canvas.mark(loci, MarkerAction.Select);
      await frame();
      const kinds: string[] = [];
      const sub = canvas.frameDrawn.subscribe((f) => kinds.push(f.kind));
      const markOnly = async (action: MarkerAction) => {
        kinds.length = 0;
        canvas.mark(loci, action);
        canvas.tick(now(), { isSynchronous: true, manualDraw: true });
        canvas.renderView({ isSynchronous: true });
        await graphics.resources.pending.whenReady();
        return [...kinds];
      };
      try {
        // over the last image
        expect(await markOnly(MarkerAction.Deselect)).toEqual(['marking']);
        canvas.tick(now(), { isSynchronous: true, manualDraw: true });
        expect(canvas.renderView({ force: true, isSynchronous: true, plan: unmarked })).toBe(true);
        await graphics.resources.pending.whenReady();
        // the host's frame left no base: the scene drawn again, not marking over the frame before it
        expect(await markOnly(MarkerAction.Select)).toEqual(['scene']);
      } finally {
        sub.unsubscribe();
      }
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  });

  it("go back to the drawing buffer when the context changes: the texture was the old device's", {
    timeout: 60_000,
  }, async () => {
    const { canvas, graphics, frame, toTexture, dispose } = await setup(
      (p) => ({ multiSample: { ...p.multiSample, mode: 'off' } }),
      true,
    );
    try {
      toTexture();
      expect(countForeground(await frame())).toBeGreaterThan(200);
      const restored = new Promise<void>((resolve) =>
        canvas.contextChanged.subscribe(({ reason }) => {
          if (reason === 'restore') resolve();
        }),
      );
      graphics.device.destroy();
      await restored;
      expect(canvas.output).toBe('drawing-buffer');
      const next = canvas.graphics as WebGPUContext;
      let time = now();
      for (let i = 0; i < 3; ++i) {
        canvas.requestDraw();
        canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
        await next.resources.pending.whenReady();
      }
      expect(next.takeErrors()).toEqual([]);
      expect(countForeground(new Uint8Array((await next.readDrawingBuffer()).data))).toBeGreaterThan(200);
    } finally {
      dispose();
    }
  });

  it('rejects handles of the other backend and textures it cannot draw into', async () => {
    const { graphics, dispose } = await setup(() => ({}));
    try {
      expect(() => graphics.wrapTarget({ framebuffer: {} as WebGLFramebuffer, width: Size, height: Size })).toThrow(
        /GPUTexture/,
      );
      const sampled = graphics.device.createTexture({
        size: [Size, Size],
        format: 'rgba8unorm',
        usage: TextureUsage.TEXTURE_BINDING,
      });
      expect(() => graphics.wrapTarget({ color: sampled })).toThrow(/RENDER_ATTACHMENT/);
      sampled.destroy();
      // drawn into, not read back: a read says so (not zeros)
      const unread = graphics.device.createTexture({
        size: [Size, Size],
        format: 'rgba8unorm',
        usage: TextureUsage.RENDER_ATTACHMENT,
      });
      const target = graphics.wrapTarget({ color: unread });
      await expect(graphics.readRenderTarget(target, 0, 0, Size, Size)).rejects.toThrow(/COPY_SRC/);
      target.destroy();
      unread.destroy();
    } finally {
      dispose();
    }
  });
});
