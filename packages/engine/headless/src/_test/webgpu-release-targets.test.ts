/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { now } from '@molstar/core/util/now';
import { MarkerAction } from '@molstar/core/util/marker-action';
import { ReleaseDelayMs } from '@molstar/graphics/canvas3d/passes/pass-targets';
import { TextureUsage } from '@molstar/graphics/gl/webgpu/constants';
import type { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

const Pdb = `${Array.from({ length: 40 }, (_, i) => {
  const f = (v: number) => v.toFixed(3).padStart(8);
  const serial = String(i + 1).padStart(5);
  const residue = String(i + 1).padStart(4);
  return `ATOM  ${serial}  CA  ALA A${residue}    ${f(Math.cos(i) * 8)}${f(Math.sin(i) * 8)}${f(i * 1.5)}  1.00  0.00           C`;
}).join('\n')}\nEND\n`;

/** every element (`EveryLoci` of the model package, which this package doesn't depend on) */
const EveryLoci = { kind: 'every-loci' as const };

/** the release delay passed (fake timers: the release timers fired, no real wait) */
const wait = (ms: number) => vi.advanceTimersByTimeAsync(ms);

/** a canvas's WebGPU context as `createCanvasOutput` uses it: its texture a real one of the configured device */
class CanvasContextStub {
  device: GPUDevice | undefined;
  format: GPUTextureFormat = 'rgba8unorm';
  texture: GPUTexture | undefined;
  unconfigured = false;
  constructor(readonly canvas: OffscreenCanvasStub) {}
  configure(config: GPUCanvasConfiguration) {
    this.device = config.device;
    this.format = config.format;
  }
  getCurrentTexture() {
    const { width, height } = this.canvas;
    if (this.texture?.width !== width || this.texture.height !== height) {
      this.texture?.destroy();
      this.texture = this.device!.createTexture({
        size: [width, height],
        format: this.format,
        usage: TextureUsage.RENDER_ATTACHMENT,
      });
    }
    return this.texture;
  }
  unconfigure() {
    this.unconfigured = true;
    this.texture?.destroy();
    this.texture = undefined;
  }
}

/** Node has neither `OffscreenCanvas` nor `VideoFrame`: the canvas a video frame is copied into, the contexts made */
class OffscreenCanvasStub {
  static contexts: CanvasContextStub[] = [];
  constructor(
    public width: number,
    public height: number,
  ) {}
  getContext(type: string) {
    if (type !== 'webgpu') return null;
    const context = new CanvasContextStub(this);
    OffscreenCanvasStub.contexts.push(context);
    return context;
  }
}

class VideoFrameStub {
  constructor(
    readonly canvas: OffscreenCanvasStub,
    readonly init: VideoFrameInit,
  ) {}
  close() {}
}

/** the globals of a video frame from the canvas stubbed (the setup restores stubbed globals after the file) */
function stubCanvasOutput() {
  OffscreenCanvasStub.contexts = [];
  vi.stubGlobal('OffscreenCanvas', OffscreenCanvasStub);
  vi.stubGlobal('VideoFrame', VideoFrameStub);
  return OffscreenCanvasStub.contexts;
}

async function addStructure(plugin: HeadlessPluginContext) {
  await plugin.init();
  const data = await plugin.builders.data.rawData({ data: Pdb, label: 'test' });
  const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
  const model = await plugin.builders.structure.createModel(trajectory);
  const structure = await plugin.builders.structure.createStructure(model);
  await plugin.builders.structure.representation.addRepresentation(structure, { type: 'spacefill' });
}

const getVideoFrame = (plugin: HeadlessPluginContext) =>
  plugin.renderer.imagePass.getVideoFrame(SyncRuntimeContext, 64, 64, undefined, { timestamp: 0 });

// pass targets take memory while the props and the scene draw into them: a pass turned off releases its targets a
// while after the change, those of the passes still drawn (and of hovering: marking) stay; an image pass releases its
// targets a while after its last render
describe.skipIf(!WebGPU.module)('releasing pass targets on WebGPU', () => {
  it('releases the targets of passes turned off, and of image passes after rendering', async () => {
    // the timeouts faked, advancing with real time too (what the GPU's work waits for runs on)
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'], shouldAdvanceTime: true });
    // (an image of samples: their targets too)
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 64, height: 64 }, { multiSample: true });
    try {
      await plugin.init();
      const data = await plugin.builders.data.rawData({ data: Pdb, label: 'test' });
      const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
      const model = await plugin.builders.structure.createModel(trajectory);
      const structure = await plugin.builders.structure.createStructure(model);
      await plugin.builders.structure.representation.addRepresentation(structure, {
        type: 'spacefill',
        typeParams: { alpha: 0.5 },
      });
      const canvas = plugin.canvas3d!;
      const passes = plugin.renderer.canvas3dContext!.passes;
      const frames = async () => {
        for (let i = 0; i < 2; ++i) {
          canvas.commit(true);
          canvas.requestDraw();
          canvas.tick(now(), { isSynchronous: true });
          await canvas.graphics.resources.pending.whenReady();
        }
      };

      await frames();
      // transparent: drawn with WBOIT
      expect(passes.draw.wboit.getByteCount()).toBeGreaterThan(0);
      expect(passes.illumination!.getByteCount()).toBe(0);

      canvas.setProps({ illumination: { ...canvas.props.illumination, enabled: true } });
      await frames();
      expect(passes.illumination!.getByteCount()).toBeGreaterThan(0);

      canvas.setProps({ illumination: { ...canvas.props.illumination, enabled: false } });
      await frames();
      // not yet: released a while after the change
      expect(passes.illumination!.getByteCount()).toBeGreaterThan(0);
      await wait(ReleaseDelayMs + 200);
      expect(passes.illumination!.getByteCount()).toBe(0);
      // still drawn into
      expect(passes.draw.wboit.getByteCount()).toBeGreaterThan(0);
      // marked, then not: the marking targets stay, kept for the next hover
      canvas.mark({ loci: EveryLoci }, MarkerAction.Highlight);
      await frames();
      const marking = passes.draw.marking.getByteCount();
      expect(marking).toBeGreaterThan(0);
      canvas.mark({ loci: EveryLoci }, MarkerAction.RemoveHighlight);
      canvas.setProps({ illumination: { ...canvas.props.illumination, enabled: false } });
      await frames();
      await wait(ReleaseDelayMs + 200);
      expect(passes.draw.marking.getByteCount()).toBe(marking);

      // an image pass releases its targets a while after its last render
      await plugin.getImageRaw({ width: 64, height: 64 });
      const { imagePass } = plugin.renderer;
      expect(imagePass.getByteCount()).toBeGreaterThan(0);
      await wait(ReleaseDelayMs + 200);
      expect(imagePass.getByteCount()).toBe(0);
      // and allocates them again
      await plugin.getImageRaw({ width: 64, height: 64 });
      expect(imagePass.getByteCount()).toBeGreaterThan(0);
    } finally {
      plugin.dispose();
      vi.useRealTimers();
    }
  });
  it('releases the canvas a video frame is copied into with the targets', async () => {
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'], shouldAdvanceTime: true });
    const contexts = stubCanvasOutput();
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 64, height: 64 });
    try {
      await addStructure(plugin);
      const { imagePass } = plugin.renderer;
      const frame = await getVideoFrame(plugin);
      expect(frame).toBeInstanceOf(VideoFrameStub);
      expect(contexts.length).toBe(1);
      expect(contexts[0].texture).toBeDefined();
      // the next frame of an export (within the delay): the same canvas
      await getVideoFrame(plugin);
      expect(contexts.length).toBe(1);
      expect(contexts[0].unconfigured).toBe(false);
      await wait(ReleaseDelayMs + 200);
      expect(imagePass.getByteCount()).toBe(0);
      expect(contexts[0].unconfigured).toBe(true);
      expect(contexts[0].texture).toBeUndefined();
      // made again by the next frame
      await getVideoFrame(plugin);
      expect(contexts.length).toBe(2);
      expect(contexts[1].unconfigured).toBe(false);
      expect(plugin.canvas3d!.graphics.takeErrors()).toEqual([]);
    } finally {
      plugin.dispose();
      vi.useRealTimers();
    }
  });

  it("keeps the canvas of a context made during a video frame's render", {
    tags: ['medium'],
    timeout: 120_000,
  }, async () => {
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'], shouldAdvanceTime: true });
    const contexts = stubCanvasOutput();
    // released and restored: a context of its own
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 64, height: 64 }, { own: true });
    try {
      await addStructure(plugin);
      const { imagePass } = plugin.renderer;
      const context = plugin.renderer.canvas3dContext!;
      const previous = plugin.canvas3d!.graphics;
      // the context replaced while the frame renders (`ImagePass.setContext`): the render starts over on the new one,
      // the release scheduled on the targets of before still runs
      const prepare = imagePass.prepare.bind(imagePass);
      vi.spyOn(imagePass, 'prepare').mockImplementationOnce(async () => {
        const lost = new Promise<void>((resolve) => context.contextLost!.subscribe(() => resolve()));
        expect(context.release!()).toBe(true);
        await lost;
        expect(await context.restore!()).toBe(true);
        return prepare();
      });
      const frame = await getVideoFrame(plugin);
      expect(frame).toBeInstanceOf(VideoFrameStub);
      expect(plugin.canvas3d!.graphics).not.toBe(previous);
      // the canvas of the context before (`init`), and that of the new one
      expect(contexts.length).toBe(2);
      expect(contexts[0].unconfigured).toBe(true);
      expect(contexts[1].unconfigured).toBe(false);
      await wait(ReleaseDelayMs + 200);
      // the release of the targets of before leaves the new context's canvas
      expect(contexts[1].unconfigured).toBe(false);
      expect(contexts[1].texture).toBeDefined();
      expect(plugin.canvas3d!.graphics.takeErrors()).toEqual([]);
    } finally {
      plugin.dispose();
      vi.useRealTimers();
    }
  });
});
