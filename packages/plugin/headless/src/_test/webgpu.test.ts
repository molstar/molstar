/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, type MockInstance, vi } from 'vitest';
import { now } from '@molstar/core/util/now';
import { Task } from '@molstar/core/task';
import { Representation } from '@molstar/graphics/repr/representation';
import { HeadlessPluginContext } from '@molstar/plugin-headless/context';
import type { WebGPUContext } from '@molstar/graphics/gl/contexts/webgpu';
import { DefaultPluginSpec } from '@molstar/plugin/default-spec';
import { clearFontAtlasCache, setCanvasModule } from '@molstar/graphics/geo/geometry/text/font-atlas';
import { ScaleLineParams } from '@molstar/graphics/canvas3d/helper/scale-line';
import { PassTargets } from '@molstar/graphics/canvas3d/passes/pass-targets';
import { EffectList } from '@molstar/graphics/canvas3d/effects/effect-list';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Canvas3D } from '@molstar/graphics/canvas3d/canvas3d';
import { WebGPU } from './webgpu-module.js';

/**
 * Ticks and draws `canvas` until it wants no more frames and its pending work is done (the representations made again
 * on a new context, their pipelines compiled, reads such as the Hi-Z levels' arrived): by time, not frames, as a
 * software adapter (CI's lavapipe) answers late
 */
async function settle(canvas: Canvas3D) {
  let time = now();
  const start = performance.now();
  while (performance.now() - start < 10_000) {
    canvas.tick((time += 16) as now.Timestamp, { isSynchronous: true, manualDraw: true });
    canvas.renderView({ isSynchronous: true });
    await canvas.graphics.resources.pending.whenReady();
    if (!canvas.wantsFrames) return;
    await new Promise((r) => setTimeout(r, 5));
  }
  throw new Error('the canvas kept wanting frames for 10 s');
}

const Pdb = `ATOM      1  N   ALA A   1      -1.458   0.000   0.000  1.00  0.00           N
ATOM      2  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C
ATOM      3  C   ALA A   1       0.551   1.420   0.000  1.00  0.00           C
ATOM      4  O   ALA A   1      -0.200   2.390   0.000  1.00  0.00           O
ATOM      5  CB  ALA A   1       0.540  -0.760  -1.210  1.00  0.00           C
ATOM      6  N   GLY A   2       1.870   1.550   0.000  1.00  0.00           N
ATOM      7  CA  GLY A   2       2.520   2.860   0.000  1.00  0.00           C
ATOM      8  C   GLY A   2       4.030   2.720   0.000  1.00  0.00           C
ATOM      9  O   GLY A   2       4.570   1.610   0.000  1.00  0.00           O
END
`;

describe.skipIf(!WebGPU.module)('HeadlessPluginContext on WebGPU', () => {
  it('tells its canvas as initialized: what waits for one (a behavior following the camera) gets it', async () => {
    const plugin = await HeadlessPluginContext.create(
      { webgpu: WebGPU.module! },
      DefaultPluginSpec(),
      { width: 16, height: 16 },
      { backend: 'webgpu' },
    );
    try {
      await plugin.init();
      let told = false;
      plugin.behaviors.canvas3d.initialized.subscribe(() => (told = true)).unsubscribe();
      expect(told).toBe(true);
      await plugin.canvas3dInitialized;
    } finally {
      plugin.dispose();
    }
  });

  it('renders a structure', { tags: ['medium'] }, async () => {
    const webgpu = WebGPU.module!;

    const plugin = await HeadlessPluginContext.create(
      { webgpu },
      DefaultPluginSpec(),
      { width: 64, height: 64 },
      { backend: 'webgpu' },
    );
    try {
      await plugin.init();
      expect(plugin.canvas3d!.graphics.capabilities.backend).toBe('webgpu');

      const data = await plugin.builders.data.rawData({ data: Pdb, label: 'test' });
      const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
      await plugin.builders.structure.hierarchy.applyPreset(trajectory, 'default');

      const image = await plugin.getImageRaw({ width: 64, height: 64 });
      expect(image.data.length).toBe(64 * 64 * 4);
      // the structure covers part of the image, the rest is background
      const first = image.data.slice(0, 4).join();
      let differing = 0;
      for (let i = 0; i < image.data.length; i += 4) {
        if (image.data.slice(i, i + 4).join() !== first) differing += 1;
      }
      expect(differing).toBeGreaterThan(64);
      expect(differing).toBeLessThan(64 * 64);

      // device loss: a new context with a new device replaces the lost one, Canvas3D is built again on it, the image
      // is the same
      const graphics = plugin.canvas3d!.graphics as WebGPUContext;
      const lostDevice = graphics.device;
      const restored = new Promise<void>((resolve) =>
        plugin.canvas3d!.contextChanged.subscribe(({ reason }) => {
          if (reason === 'restore') resolve();
        }),
      );
      lostDevice.destroy();
      await restored;
      const next = plugin.canvas3d!.graphics as WebGPUContext;
      expect(next).not.toBe(graphics);
      expect(next.device).not.toBe(lostDevice);
      expect(next.isContextLost).toBe(false);
      await settle(plugin.canvas3d!);
      const restoredImage = await plugin.getImageRaw({ width: 64, height: 64 });
      expect(restoredImage.data).toEqual(image.data);

      // release on purpose (e.g. a canvas out of view): the device is destroyed and the loss reported, but the context
      // stays lost until `restore`, which builds everything again on a new device, the image the same
      const context = plugin.renderer.canvas3dContext!;
      const lost = new Promise<void>((resolve) => context.contextLost!.subscribe(() => resolve()));
      let restores = 0;
      const sub = plugin.canvas3d!.contextChanged.subscribe(({ reason }) => {
        if (reason === 'restore') restores += 1;
      });
      expect(await context.restore!()).toBe(false);
      expect(context.release!()).toBe(true);
      expect(context.release!()).toBe(false);
      await lost;
      expect(context.isReleased).toBe(true);
      expect(context.graphics).toBe(next);
      expect(next.isContextLost).toBe(true);
      // not restored on its own
      await new Promise((resolve) => setTimeout(resolve, 100));
      expect(restores).toBe(0);
      expect(context.graphics).toBe(next);

      expect(await context.restore!()).toBe(true);
      sub.unsubscribe();
      expect(restores).toBe(1);
      expect(context.isReleased).toBe(false);
      const reacquired = plugin.canvas3d!.graphics as WebGPUContext;
      expect(reacquired).not.toBe(next);
      expect(reacquired.isContextLost).toBe(false);
      await settle(plugin.canvas3d!);
      const reacquiredImage = await plugin.getImageRaw({ width: 64, height: 64 });
      expect(reacquiredImage.data).toEqual(image.data);
    } finally {
      plugin.dispose();
    }
  });

  it('reads the image it rendered: the targets kept until read, however soon after a render they are released', async () => {
    const plugin = await HeadlessPluginContext.create(
      { webgpu: WebGPU.module! },
      DefaultPluginSpec(),
      { width: 64, height: 64 },
      { backend: 'webgpu' },
    );
    let released: MockInstance | undefined;
    try {
      await plugin.init();
      const data = await plugin.builders.data.rawData({ data: Pdb, label: 'test' });
      const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
      await plugin.builders.structure.hierarchy.applyPreset(trajectory, 'default');

      // released as soon as the event loop turns, and the waits for pending work (the read's copy pipeline: compiling
      // on WebGL under load) a few ms longer: where the release was scheduled after the render alone, it came before
      // the copy, which read released storage, zeros
      const scheduleRelease = PassTargets.prototype.scheduleRelease;
      // restored in this test (the setup restores spies after the file only): on the prototype, the file's other tests'
      released = vi.spyOn(PassTargets.prototype, 'scheduleRelease').mockImplementation(function (
        this: PassTargets,
        release,
      ) {
        scheduleRelease.call(this, release, 0);
      });
      const { pending } = plugin.canvas3d!.graphics.resources;
      const whenReady = pending.whenReady.bind(pending);
      vi.spyOn(pending, 'whenReady').mockImplementation(async () => {
        await whenReady();
        await new Promise((resolve) => setTimeout(resolve, 5));
      });
      // an image pass's own read (screenshots, the visual tests), not the headless helper's; Node has no `ImageData`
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
      plugin.canvas3d!.commit(true);
      const image = await plugin.renderer.imagePass.getImageData(SyncRuntimeContext, 64, 64);
      // the structure covers part of the image, the rest is background
      const first = image.data.slice(0, 4).join();
      let differing = 0;
      for (let i = 0; i < image.data.length; i += 4) {
        if (image.data.slice(i, i + 4).join() !== first) differing += 1;
      }
      expect(differing).toBeGreaterThan(64);
      expect(first).not.toBe('0,0,0,0');
    } finally {
      released?.mockRestore();
      plugin.dispose();
    }
  });

  it("draws the chain's effects in their order with the canvas's priority", async () => {
    const plugin = await HeadlessPluginContext.create(
      { webgpu: WebGPU.module! },
      DefaultPluginSpec(),
      { width: 16, height: 16 },
      { backend: 'webgpu' },
    );
    let screenFor: MockInstance | undefined;
    try {
      await plugin.init();
      const data = await plugin.builders.data.rawData({ data: Pdb, label: 'test' });
      const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
      await plugin.builders.structure.hierarchy.applyPreset(trajectory, 'default');
      const canvas = plugin.canvas3d!;
      const priority = { antialiasing: 3, sharpening: -2 };
      canvas.setProps({ postprocessing: { ...canvas.props.postprocessing, priority } });
      screenFor = vi.spyOn(EffectList.prototype, 'screenFor');
      await plugin.getImageRaw({ width: 16, height: 16 });
      expect(screenFor).toHaveBeenCalledWith(priority);
    } finally {
      screenFor?.mockRestore();
      plugin.dispose();
    }
  });

  it("keeps the caller's post-processing as given: an effect not listed turned off in the image's copy", async () => {
    // the image's labels drawn into a font atlas, which Node has no canvas for: a stand-in that draws nothing
    const context = {
      measureText: () => ({ width: 8 }),
      clearRect() {},
      fillText() {},
      getImageData: (_x: number, _y: number, w: number, h: number) => ({ data: new Uint8ClampedArray(w * h * 4) }),
    };
    setCanvasModule({ createCanvas: () => ({ getContext: () => context }) });
    const plugin = await HeadlessPluginContext.create(
      { webgpu: WebGPU.module! },
      DefaultPluginSpec(),
      { width: 16, height: 16 },
      { backend: 'webgpu' },
    );
    try {
      await plugin.init();
      const canvas = plugin.canvas3d!;
      const glow = { name: 'on', params: { strength: 2 } };
      const postprocessing = { ...canvas.props.postprocessing, glow } as typeof canvas.props.postprocessing;
      const pass = canvas.getImagePass({ postprocessing });
      pass.setProps({ postprocessing });
      // the image draws no glow (not listed), the caller's value kept
      expect((pass.props.postprocessing as Record<string, unknown>).glow).toMatchObject({ name: 'off' });
      expect((postprocessing as Record<string, unknown>).glow).toBe(glow);
    } finally {
      plugin.dispose();
      // the module state put back (files share their worker's modules)
      setCanvasModule(undefined as never);
    }
  });

  it('stays lost where its context cannot be made again: no unhandled rejection', async () => {
    const plugin = await HeadlessPluginContext.create(
      { webgpu: WebGPU.module! },
      DefaultPluginSpec(),
      { width: 16, height: 16 },
      { backend: 'webgpu' },
    );
    const error = vi.spyOn(console, 'error').mockImplementation(() => {});
    try {
      await plugin.init();
      const context = plugin.canvas3dContext!;
      const graphics = context.graphics as WebGPUContext;
      graphics.recreate = () => Promise.reject(new Error('no device'));
      const lost = new Promise<void>((resolve) => context.contextLost!.subscribe(() => resolve()));
      graphics.device.destroy();
      await lost;
      // the rejection handled: said, the context not replaced
      await new Promise((resolve) => setTimeout(resolve, 10));
      expect(error).toHaveBeenCalledWith('Graphics context not restored', expect.any(Error));
      expect(context.graphics).toBe(graphics);
    } finally {
      error.mockRestore();
      plugin.dispose();
    }
  });

  it("tells the plugin's log of a representation that fails on a new context, by its name", async () => {
    const plugin = await HeadlessPluginContext.create(
      { webgpu: WebGPU.module! },
      DefaultPluginSpec(),
      { width: 16, height: 16 },
      { backend: 'webgpu' },
    );
    try {
      await plugin.init();
      // a representation the canvas updates itself for the new context, failing there
      const repr: Representation.Any = {
        ...Representation.Empty,
        label: 'failing',
        createOrUpdate: () =>
          Task.create('failing', async () => {
            throw new Error('not on this context');
          }),
      };
      plugin.canvas3d!.add(repr);
      const errors: string[] = [];
      const failed = new Promise<void>((resolve) => plugin.canvas3d!.representationFailed.subscribe(() => resolve()));
      plugin.events.log.subscribe((e) => {
        if (e.type === 'error') errors.push(String(e.message));
      });
      const context = plugin.renderer.canvas3dContext!;
      const lost = new Promise<void>((resolve) => context.contextLost!.subscribe(() => resolve()));
      expect(context.release!()).toBe(true);
      await lost;
      expect(await context.restore!()).toBe(true);
      await failed;
      expect(errors).toEqual(["'failing' could not be drawn with webgpu: not on this context"]);
    } finally {
      plugin.dispose();
    }
  });

  it('draws the scale line again on a new context (the screen layer made again, as the axes)', {
    tags: ['medium'],
  }, async () => {
    // its label drawn into a font atlas, which Node has no canvas for: a stand-in that draws nothing (the line drawn)
    const context = {
      measureText: () => ({ width: 8 }),
      clearRect() {},
      fillText() {},
      getImageData: (_x: number, _y: number, w: number, h: number) => ({ data: new Uint8ClampedArray(w * h * 4) }),
    };
    setCanvasModule({ createCanvas: () => ({ getContext: () => context }) });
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
    const plugin = await HeadlessPluginContext.create(
      { webgpu: WebGPU.module! },
      DefaultPluginSpec(),
      { width: 64, height: 64 },
      { backend: 'webgpu' },
    );
    try {
      await plugin.init();
      const data = await plugin.builders.data.rawData({ data: Pdb, label: 'test' });
      const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
      await plugin.builders.structure.hierarchy.applyPreset(trajectory, 'default');
      // the canvas's frame (what draws the screen layer; an image export draws its own camera helper)
      const canvas = plugin.canvas3d!;
      let time = now();
      const image = async () => {
        for (let i = 0; i < 4; ++i) {
          canvas.commit(true);
          canvas.requestDraw();
          canvas.tick((time += 100) as now.Timestamp, { isSynchronous: true });
          await canvas.graphics.resources.pending.whenReady();
        }
        return Array.from((await (canvas.graphics as WebGPUContext).readDrawingBuffer()).data);
      };
      const without = await image();
      plugin.canvas3d!.setProps({
        camera: { helper: { scale: { name: 'on', params: PD.getDefaultValues(ScaleLineParams) } } },
      } as never);
      const drawn = await image();
      expect(drawn).not.toEqual(without);

      const lostDevice = (plugin.canvas3d!.graphics as WebGPUContext).device;
      const restored = new Promise<void>((resolve) =>
        plugin.canvas3d!.contextChanged.subscribe(({ reason }) => {
          if (reason === 'restore') resolve();
        }),
      );
      lostDevice.destroy();
      await restored;
      expect(await image()).toEqual(drawn);
    } finally {
      plugin.dispose();
      // the module state put back (files share their worker's modules): the canvas module and its atlases
      setCanvasModule(undefined as never);
      clearFontAtlasCache();
    }
  });
});
