/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Canvas3DProps } from '@molstar/graphics/canvas3d/canvas3d';
import { BloomProducer } from '@molstar/graphics/canvas3d/effects/bloom';
import type { ComposeProducer } from '@molstar/graphics/canvas3d/effects/compose';
import { OcclusionProducer } from '@molstar/graphics/canvas3d/effects/occlusion';
import { OutlineProducer } from '@molstar/graphics/canvas3d/effects/outline';
import { createWebGPUContext, requestWebGPUDevice, type WebGPUContext } from '@molstar/graphics/gl/contexts/webgpu';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { WebGPU } from './webgpu-module.js';

const Size = 32;

/** a block of 2 × 2 × 2 carbons in the middle of the view */
const Pdb = `${Array.from({ length: 8 }, (_, i) => {
  const f = (v: number) => v.toFixed(3).padStart(8);
  const [x, y, z] = [i % 2, Math.floor(i / 2) % 2, Math.floor(i / 4)].map((v) => (v - 0.5) * 1.5);
  const serial = String(i + 1).padStart(5);
  const residue = String(i + 1).padStart(4);
  return `ATOM  ${serial}  C   ALA A${residue}    ${f(x)}${f(y)}${f(z)}  1.00  0.00           C`;
}).join('\n')}\nEND\n`;

const Producers: readonly ComposeProducer<any>[] = [OcclusionProducer, OutlineProducer, BloomProducer];

/** A context of the caller's (`HeadlessScreenshotHelperOptions.graphics`): the plugin's canvas context does not own it */
async function createCallerContext(requestDevice?: (gpu: GPU) => Promise<GPUDevice | undefined>) {
  const gpu = WebGPU.module!.create([]);
  const device = await requestWebGPUDevice('default', gpu);
  return createWebGPUContext(device!, {
    width: Size,
    height: Size,
    // also keeps `gpu` alive with the context (collecting it while its device is in use crashes Dawn's bindings)
    requestDevice: requestDevice ? () => requestDevice(gpu) : () => requestWebGPUDevice('default', gpu),
    ownsDevice: true,
  });
}

/** A plugin drawing a spacefill block with `graphics`, the effects of `Producers` on */
async function createPlugin(graphics: WebGPUContext) {
  const plugin = await HeadlessPluginContext.create(
    { webgpu: WebGPU.module! },
    DefaultPluginSpec(),
    { width: Size, height: Size },
    { backend: 'webgpu', graphics },
  );
  await plugin.init();
  const data = await plugin.builders.data.rawData({ data: Pdb, label: 'block' });
  const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
  const model = await plugin.builders.structure.createModel(trajectory);
  const structure = await plugin.builders.structure.createStructure(model);
  await plugin.builders.structure.representation.addRepresentation(structure, {
    type: 'spacefill',
    typeParams: { emissive: 0.6 },
  });
  const canvas = plugin.canvas3d!;
  const postprocessing: Record<string, unknown> = {};
  for (const producer of Producers) {
    postprocessing[producer.id] = {
      name: 'on',
      params: PD.getDefaultValues(((producer.param as PD.Mapped<any>).map('on') as PD.Group<any>).params),
    };
  }
  canvas.setProps((p: Canvas3DProps) => ({ postprocessing: { ...p.postprocessing, ...postprocessing } }));
  canvas.requestCameraReset({ durationMs: 0 });
  let time: number = now();
  for (let i = 0; i < 4; ++i) {
    await graphics.resources.pending.whenReady();
    canvas.requestDraw();
    canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
  }
  await graphics.resources.pending.whenReady();
  return plugin;
}

/** Whether `ctx` was destroyed: its `contextLost` completed (`GraphicsContext.destroy`) */
function isDestroyed(ctx: GraphicsContext) {
  let completed = false;
  ctx.contextLost.subscribe({ complete: () => (completed = true) }).unsubscribe();
  return completed;
}

// right after a real loss there may be no device yet (the GPU process restarting): `recreate` asks again
describe.skipIf(!WebGPU.module)('recreating a lost WebGPU context', () => {
  it('asks for a device again while none is given', async () => {
    // the module's globals (usage flags) set up as for the plugin
    const plugin = await HeadlessPluginContext.create(
      { webgpu: WebGPU.module! },
      DefaultPluginSpec(),
      { width: 16, height: 16 },
      { backend: 'webgpu' },
    );
    const gpu = WebGPU.module!.create([]);
    const device = await requestWebGPUDevice('default', gpu);
    let requests = 0;
    const ctx = createWebGPUContext(device!, {
      width: 16,
      height: 16,
      requestDevice: async () => (++requests < 3 ? undefined : requestWebGPUDevice('default', gpu)),
      ownsDevice: true,
    });
    try {
      const lost = new Promise<void>((resolve) => ctx.contextLost.subscribe(() => resolve()));
      expect(ctx.simulateContextLoss()).toBe(true);
      await lost;
      const next = await ctx.recreate();
      expect(requests).toBe(3);
      expect(next).toBeDefined();
      expect(next!.isContextLost).toBe(false);
      next!.destroy();
    } finally {
      ctx.destroy({ lost: true });
      plugin.dispose();
    }
  });
});

/** The resource kinds the passes make: their targets, and their renderables' buffers */
const Kinds = ['texture', 'renderbuffer', 'attribute'] as const;

function counts(graphics: GraphicsContext) {
  const { resourceCounts } = graphics.stats;
  return Object.fromEntries(Kinds.map((k) => [k, resourceCounts[k]])) as Record<(typeof Kinds)[number], number>;
}

// a canvas context on a context of the caller's (`fromGraphicsWithoutCanvas`, not owned): disposed, it frees what its
// passes made on the context and leaves the context; a replacement of a lost context finishing after it is not
// installed
describe.skipIf(!WebGPU.module)('a canvas context on a caller’s WebGPU context', () => {
  it('frees its passes on dispose, the context kept', { tags: ['medium'], timeout: 60_000 }, async () => {
    const graphics = await createCallerContext();
    try {
      const before = counts(graphics);
      const plugin = await createPlugin(graphics);
      const context = plugin.canvas3dContext!;
      const drawn = counts(graphics);
      // what an image pass holds (made with its canvas, not freed with it): the plugin's renderer has one
      const image = plugin.canvas3d!.getImagePass(plugin.renderer.imagePass.props);
      image.setSize(Size, Size);
      const imagePass = Object.fromEntries(Kinds.map((k) => [k, counts(graphics)[k] - drawn[k]]));
      expect(imagePass.texture).toBeGreaterThan(0);

      // the canvas first, its context after: what the context's dispose frees is its passes'
      plugin.dispose({ doNotDisposeCanvas3DContext: true });
      const canvasDisposed = counts(graphics);
      context.dispose();
      await graphics.resources.pending.whenReady();
      const disposed = counts(graphics);
      for (const k of Kinds) {
        expect(disposed[k], `${k}: freed by the context's dispose`).toBeLessThan(canvasDisposed[k]);
        // the targets of all its passes (the effects' instances and chain made theirs on it): the image passes' left
        if (k !== 'attribute') {
          expect(disposed[k], `${k}: only the image passes' left`).toBe(before[k] + 2 * imagePass[k]);
        }
      }

      // the caller's context kept: not lost, drawing a plugin again
      expect(graphics.isContextLost).toBe(false);
      expect(isDestroyed(graphics)).toBe(false);
      const again = await createPlugin(graphics);
      expect(counts(graphics).texture).toBeGreaterThan(disposed.texture);
      again.dispose();
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      graphics.destroy();
    }
  });

  it('destroys a replacement finishing after dispose, not installing it', { timeout: 60_000 }, async () => {
    // the device for the replacement given when the test says
    let give!: () => void;
    const given = new Promise<void>((resolve) => (give = resolve));
    let requests = 0;
    const graphics = await createCallerContext(async (gpu) => {
      requests += 1;
      await given;
      return requestWebGPUDevice('default', gpu);
    });
    // the replacement the canvas context asks for (`GraphicsContext.recreate`, on the lost context)
    const recreate = graphics.recreate;
    let replacement: Promise<GraphicsContext | undefined> | undefined;
    graphics.recreate = () => (replacement = recreate());
    const plugin = await createPlugin(graphics);
    const context = plugin.canvas3dContext!;
    try {
      const lost = new Promise<void>((resolve) => graphics.contextLost.subscribe(() => resolve()));
      expect(graphics.simulateContextLoss()).toBe(true);
      await lost;
      // the replacement in flight: the device asked for, not given yet
      expect(replacement).toBeDefined();
      expect(requests).toBe(1);
      plugin.dispose();

      give();
      const next = await replacement;
      // made (the lost context left to its caller, not destroyed), then destroyed by the disposed canvas context
      expect(next).toBeDefined();
      expect(isDestroyed(next!)).toBe(true);
      expect(context.graphics).toBe(graphics);
      // the lost context stays the caller's to destroy
      expect(isDestroyed(graphics)).toBe(false);
      expect((next as WebGPUContext).takeErrors()).toEqual([]);
    } finally {
      graphics.destroy({ lost: true });
    }
  });
});
