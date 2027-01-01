/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { Color } from '@molstar/core/util/color';
import { MarkerAction } from '@molstar/core/util/marker-action';
import { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { MaxFrameHoldMs } from '@molstar/graphics/canvas3d/prepare';
import { BloomPass } from '@molstar/graphics/canvas3d/passes/bloom';
import { DenoisePass, getDenoiseTolerance } from '@molstar/graphics/canvas3d/passes/denoise';
import { ImagePass } from '@molstar/graphics/canvas3d/passes/image';
import { OutlinePass } from '@molstar/graphics/canvas3d/passes/outline';
import { BloomParams, type IlluminationProps, OutlineParams } from '@molstar/graphics/canvas3d/passes/params';
import { TraceQuality, type TraceWork } from '@molstar/graphics/canvas3d/passes/trace-quality';
import type { TracingHistory } from '@molstar/graphics/canvas3d/passes/tracing';
import { TracingPass } from '@molstar/graphics/canvas3d/passes/tracing';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { WebGPUContext } from '@molstar/graphics/gl/contexts/webgpu';
import { setOccluderGrid } from '@molstar/graphics/gl/occluder-grid';
import { EveryLoci } from '@molstar/model/model/loci';
import { until } from '@molstar/test-harness/wait';
import { expectDenoised, expectFilled } from './denoised-light.js';
import { stepClock } from './step-clock.js';
import {
  addMoreAtoms,
  BlackWhiteRed,
  Bonded,
  Coarse,
  createTicks,
  expectDarkBacks,
  expectDarkSides,
  expectDenoisedImage,
  expectEmittedOnce,
  expectFacetsUnoccluded,
  expectFilledIn,
  expectHiddenByRidge,
  expectHiddenFromLights,
  expectLitByEachLight,
  expectLitContact,
  expectLitScattered,
  expectOverWhite,
  expectReceiverColored,
  expectReflected,
  expectSpread,
  expectUnoccluded,
  getTracingPass,
  LightValley,
  PartOfCanvas,
  showAtoms,
  SideLights,
  StrongLights,
  traceApart,
  traceAtoms,
  traceBetween,
  traceBowl,
  traceDenoised,
  traceEmitter,
  traceFilled,
  traceLayers,
  traceNoise,
  traceOverWhite,
  traceRidge,
  traceScattered,
  Unlit,
  Valley,
} from './traced-light.js';
import {
  expectImageMarked,
  expectReadDepth,
  expectSeenThrough,
  ReadViews,
  SeenThrough,
  traceMarked,
  traceMarkedImage,
} from './traced-marking.js';
import { expectRanges } from './traced-ranges.js';
import { createWebGPUPlugin, holdPipelines } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

const Size = { width: 64, height: 64 };

/** the quality climbs by a ray a frame faster than `targetFps`, from the second iteration on, up to 4 */
const Climbing: Partial<IlluminationProps> = { steps: 1, refineSteps: 0, rendersPerFrame: [1, 4] };

type Quality = Pick<IlluminationProps, 'steps' | 'refineSteps'> & { rendersPerFrame: number };

/** the quality of each iteration drawn from here on (the pass's own, adapted to the frame times) */
function watchQuality() {
  type Adapts = { getAdjustedProps(...args: unknown[]): Quality };
  const adjusted = vi.spyOn(TracingPass.prototype as unknown as Adapts, 'getAdjustedProps');
  return () => adjusted.mock.results.map((r) => r.value as Quality);
}

/** the rays a pixel of each */
function watchRays() {
  const quality = watchQuality();
  return () => quality().map((q) => q.rendersPerFrame);
}

/**
 * What the iterations drawn from here on add up, in order: `trace <weight>` into the average of a pixel's rays,
 * `compose` an image of it, `sample <weight>` that image into the average of the jitter samples
 */
function watchAverages(graphics: GraphicsContext) {
  const log: string[] = [];
  const { beginRenderPass, setBlendConstant } = graphics;
  const Averages: Record<string, string> = { trace: 'trace', compose: 'compose', 'multi-sample compose': 'sample' };
  vi.spyOn(graphics, 'beginRenderPass').mockImplementation((target, options) => {
    const name = Averages[options?.label ?? ''];
    if (name) log.push(name);
    beginRenderPass(target, options);
  });
  vi.spyOn(graphics, 'setBlendConstant').mockImplementation((r, g, b, a) => {
    if (log.at(-1) === 'trace' || log.at(-1) === 'sample') log[log.length - 1] += ` ${+r.toFixed(3)}`;
    setBlendConstant(r, g, b, a);
  });
  return log;
}

/** How much the light may differ in the denoised images drawn from here on */
function watchTolerances() {
  const render = vi.spyOn(DenoisePass.prototype, 'render');
  return () => render.mock.calls.filter(([b]) => b.drawing).map(([, , , tolerance]) => tolerance);
}

/** what tracing keeps of the canvas's view */
function getHistory(plugin: HeadlessPluginContext) {
  return (getTracingPass(plugin) as unknown as { h: TracingHistory }).h;
}

/** how far the rays of a pixel are in the sequence that spreads their directions */
function getSpreadRays(plugin: HeadlessPluginContext): number {
  return getHistory(plugin).allRays;
}

/**
 * The canvas's frames as its own loop asks for them, which wait for the GPU: `tick` one, `frame` one and the GPU's end of
 * it, `rest` till none is due. `held`: a frame ends once `end` says so
 */
function createLoop(plugin: HeadlessPluginContext, held = false) {
  const canvas = plugin.canvas3d!;
  const { graphics } = canvas;
  let time: number = now();
  const sent: (() => void)[] = [];
  const settle = () => new Promise((resolve) => setImmediate(resolve));
  if (held) {
    vi.spyOn(graphics, 'watchGpuCommands').mockImplementation(() => new Promise((resolve) => void sent.push(resolve)));
  }
  const tick = (options?: { isSynchronous: boolean; mayWait?: boolean }) =>
    canvas.tick((time += 20) as now.Timestamp, options);
  const frame = async () => {
    tick();
    await graphics.waitForGpuCommandsComplete();
    await settle();
  };
  return {
    tick,
    frame,
    rest: async () => {
      for (let i = 0; i < 200 && canvas.wantsFrames; ++i) {
        // a frame that waits for what compiles draws nothing: some hundred of them passed before a slow machine had it
        await graphics.resources.pending.whenReady();
        await frame();
      }
    },
    get unfinished() {
      return sent.length;
    },
    /** the GPU ends the frame sent first */
    end: async () => {
      sent.shift()?.();
      await settle();
    },
  };
}

afterEach(() => {
  vi.useRealTimers();
  vi.restoreAllMocks();
});

describe.skipIf(!WebGPU.module)('illumination on WebGPU', () => {
  for (const shadowEnable of [false, true]) {
    it(`does not occlude a lone atom by itself, shadows ${shadowEnable ? 'on' : 'off'}`, {
      tags: ['medium'],
    }, async () => {
      const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
      try {
        const atom = { position: [0, 0, 0], color: Color(0x804020) } as const;
        const [pixels] = (await traceAtoms(plugin, [atom], { rays: 8, shadowEnable }))!;
        expectUnoccluded(pixels);
      } finally {
        plugin.dispose();
      }
    });
  }

  it('does not occlude a lone atom by its own facets where its mesh is coarse', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
    try {
      const atom = { position: [0, 0, 0], color: Color(0x804020) } as const;
      const options = { rays: 32, closer: true, shadowEnable: true, typeParams: Coarse };
      const [pixels] = (await traceAtoms(plugin, [atom], options))!;
      expectFacetsUnoccluded(pixels);
    } finally {
      plugin.dispose();
    }
  });

  it('casts a shadow on a coarse mesh as on what it stands for', { tags: ['medium'] }, async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
    try {
      expectHiddenByRidge(plugin, (await traceRidge(plugin))!);
    } finally {
      plugin.dispose();
    }
  });

  it('leaves no dark line where atoms meet', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
    try {
      const options = { rays: 64, closer: true, shadowEnable: false };
      expectLitContact(plugin, Bonded, (await traceAtoms(plugin, Bonded, options))!);
    } finally {
      plugin.dispose();
    }
  });

  for (const view of [undefined, PartOfCanvas]) {
    const where = view ? ', in a view of part of the canvas' : '';
    it(`lights a surface by each light that reaches it${where}`, { tags: ['medium'] }, async () => {
      const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
      try {
        const options = { rays: 64, closer: true, lights: SideLights, shadowEnable: true, bounces: 1, view };
        expectLitByEachLight(plugin, Valley, (await traceAtoms(plugin, Valley, options))!);
      } finally {
        plugin.dispose();
      }
    });
  }

  it('takes the shadows of strong lights off the light, not off what is shown of it', {
    tags: ['medium'],
  }, async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
    try {
      const options = { rays: 64, closer: true, lights: StrongLights, shadowEnable: true, bounces: 1 };
      expectLitByEachLight(plugin, LightValley, (await traceAtoms(plugin, LightValley, options))!);
    } finally {
      plugin.dispose();
    }
  });

  it('keeps what a ray hits beside an outline', { tags: ['medium'] }, async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
    try {
      expectLitScattered(plugin, (await traceScattered(plugin))!);
    } finally {
      plugin.dispose();
    }
  });

  it('traces an image as wide as the device allows', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
    try {
      await showAtoms(plugin, BlackWhiteRed, { maxIterations: 0 });
      const { graphics, props } = plugin.canvas3d!;
      const { imagePass } = plugin.renderer;
      imagePass.setProps({ illumination: props.illumination });
      const drawn = async (width: number) => {
        const { data, grid } = await imagePass.getPixels(SyncRuntimeContext, width, 16);
        expect(grid.tiles.length).toBe(1);
        // (the background is blue, no atom is)
        let pixels = 0;
        for (let i = 0; i < data.length; i += 4) if (data[i + 3] === 255 && data[i + 2] < 250) pixels += 1;
        return pixels;
      };
      // none where what the rays read does not fit into a texture
      expect(await drawn(ImagePass.maxTargetSize(graphics))).toBeGreaterThan(0.9 * (await drawn(64)));
    } finally {
      plugin.dispose();
    }
  });

  it('draws outlines and bloom once for the iterations that see the same scene', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
    try {
      const canvas = plugin.canvas3d!;
      await showAtoms(plugin, BlackWhiteRed, {
        maxIterations: 5,
        ignoreOutline: false,
        rendersPerFrame: [1, 1],
        targetFps: 0,
      });
      const { postprocessing } = canvas.props;
      const outline = { name: 'on' as const, params: PD.getDefaultValues(OutlineParams) };
      const bloom = {
        name: 'on' as const,
        params: { ...PD.getDefaultValues(BloomParams), mode: 'luminosity' as const, threshold: 0 },
      };
      canvas.setProps({ postprocessing: { ...postprocessing, enabled: true, outline, bloom } });
      const { frame, warmUp } = createTicks(plugin);
      // as the canvas does while idle, at any time; other props than drawn
      const prepareOthers = () => canvas.prepare({ props: { postprocessing } });
      await prepareOthers();
      await warmUp();
      const passes = [OutlinePass, BloomPass].map((pass) => vi.spyOn(pass.prototype, 'render'));
      /** how often each drew in `iterations` from here on, the first of a new image where `anew` */
      const draws = async (iterations: number, anew: boolean, isPreparing = false) => {
        for (const pass of passes) pass.mockClear();
        for (let i = 0; i < iterations; ++i) {
          if (isPreparing) await prepareOthers();
          await frame(anew && i === 0);
        }
        return passes.map((pass) => pass.mock.calls.filter(([b]) => b.drawing).length);
      };
      const read = async () =>
        Array.from((await canvas.graphics.readTextureData(getTracingPass(plugin)!.composeTarget.texture)).array);
      expect(await draws(4, true)).toEqual([1, 1]);
      const image = await read();
      expect(await draws(4, false)).toEqual([0, 0]);
      expect(await draws(4, true, true)).toEqual([1, 1]);
      expect(await read()).toEqual(image);
    } finally {
      plugin.dispose();
    }
  });

  for (const steps of [9, 2]) {
    it(`finds what hides a light from a pixel far off, by ${steps} steps a ray`, async () => {
      const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
      try {
        expectHiddenFromLights(plugin, (await traceApart(plugin, steps))!, steps);
      } finally {
        plugin.dispose();
      }
    });
  }

  it('casts no shadow of a light on what is drawn unlit', { tags: ['medium'] }, async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
    try {
      const options = { rays: 64, closer: true, lights: SideLights, shadowEnable: true, typeParams: Unlit };
      expectLitContact(plugin, Bonded, (await traceAtoms(plugin, Bonded, options))!);
    } finally {
      plugin.dispose();
    }
  });

  it('reflects as much light onto a surface as paths cast at the others bring', { tags: ['medium'] }, async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
    try {
      expectReflected(plugin, (await traceBowl(plugin))!);
    } finally {
      plugin.dispose();
    }
  });

  it('takes a surface that a ray meets from behind for its back', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
    try {
      expectDarkBacks(plugin, (await traceBetween(plugin))!);
    } finally {
      plugin.dispose();
    }
  });

  it('takes no light off the sides of surfaces that the image does not show', { tags: ['medium'] }, async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
    try {
      expectDarkSides(plugin, (await traceLayers(plugin))!);
    } finally {
      plugin.dispose();
    }
  });

  it('gives reflected light the color of the surface it falls on', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
    try {
      expectReceiverColored((await traceAtoms(plugin, BlackWhiteRed, { rays: 32 }))!);
    } finally {
      plugin.dispose();
    }
  });

  it('shows what a surface gives off once, however much covers it', { tags: ['medium'] }, async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
    try {
      expectEmittedOnce(plugin, (await traceEmitter(plugin))!);
    } finally {
      plugin.dispose();
    }
  });

  it('shows what gives off light brighter than white in linear light', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
    try {
      expectOverWhite((await traceOverWhite(plugin))!);
    } finally {
      plugin.dispose();
    }
  });

  it('leaves less noise than random rays would', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
    try {
      expectSpread((await traceNoise(plugin))!);
    } finally {
      plugin.dispose();
    }
  });

  it('denoises an image, of one ray a pixel and of many', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
    try {
      expectDenoisedImage((await traceDenoised(plugin))!);
    } finally {
      plugin.dispose();
    }
  });

  it('fills in a view that moves by the times of its rests, and nothing that stays', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
    try {
      const canvas = plugin.canvas3d!;
      const { multiSample } = canvas.props;
      // no GPU has a ray in a frame's time
      const props = { rendersPerFrame: [1, 4] as [number, number], targetFps: 1e4 };
      await showAtoms(plugin, BlackWhiteRed, props);
      await createTicks(plugin).warmUp();
      const loop = createLoop(plugin);
      // (many iterations: two on end agree)
      await loop.rest();
      canvas.setProps({ illumination: { ...canvas.props.illumination, maxIterations: 2 } });
      await loop.rest();
      const quality = watchQuality();
      const isFilled = () => quality().map((q) => (q as TraceWork).isQuarter);
      const move = async (n: number) => {
        const before = quality().length;
        const { position } = canvas.camera.state;
        canvas.camera.setState({ position: Vec3.create(position[0] + 1, position[1], position[2]) }, 0);
        await loop.frame();
        await loop.rest();
        expect(quality().length - before).toBe(n);
        return isFilled().slice(before);
      };
      expect(await move(4)).toEqual([true, false, false, false]);
      const tracing = getTracingPass(plugin)!;
      expect(tracing.isQuarter).toBe(false);
      // the rays of the three
      expect(tracing.rays).toBe(3);

      // an iteration alone stays, and so does that of a sample
      const { illumination } = canvas.props;
      canvas.setProps({ userInteractionReleaseMs: 0, illumination: { ...illumination, maxIterations: 0 } });
      expect(await move(1)).toEqual([false]);
      canvas.setProps({ illumination, multiSample: { ...multiSample, mode: 'on', sampleLevel: 2 } });
      expect(await move(4)).toEqual([false, false, false, false]);
      canvas.setProps({ multiSample: { ...multiSample, mode: 'on', sampleLevel: 1 } });
      expect(await move(4)).toEqual([true, false, false, false]);
    } finally {
      plugin.dispose();
    }
  });

  for (const view of [undefined, PartOfCanvas]) {
    it(`traces one pixel in four for a view that moves${view ? ' in part of the canvas' : ''}`, {
      tags: ['medium'],
    }, async () => {
      // (of odd sizes both ways)
      const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 61, height: 63 }, { own: true });
      try {
        expectFilledIn((await traceFilled(plugin, view))!);
      } finally {
        plugin.dispose();
      }
    });
  }

  for (const mode of ['perspective', 'orthographic'] as const) {
    it(`finds the surfaces that a ray may meet in cells of any size, ${mode}`, async () => {
      const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
      try {
        await plugin.init();
        await expectRanges(plugin.canvas3d!.graphics, mode);
        await expectRanges(plugin.canvas3d!.graphics, mode, 3);
      } finally {
        plugin.dispose();
      }
    });

    it(`fills in the light of pixels not traced along a surface, not past it, ${mode}`, async () => {
      const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
      try {
        await plugin.init();
        await expectFilled(plugin.canvas3d!.graphics, mode);
      } finally {
        plugin.dispose();
      }
    });

    it(`denoises along a surface, not past it, ${mode}`, async () => {
      const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
      try {
        await plugin.init();
        await expectDenoised(plugin.canvas3d!.graphics, mode);
      } finally {
        plugin.dispose();
      }
    });
  }

  it('is prepared ahead, the denoise too: turned on, it compiles nothing', { tags: ['medium'] }, async () => {
    // a context of its own: what it compiles
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size, { own: true });
    try {
      await showAtoms(plugin, BlackWhiteRed, { enabled: false });
      const canvas = plugin.canvas3d!;
      // prepared here alone, not in idle time as well
      canvas.setAttribs({ warmUp: false });
      const { frame, warmUp } = createTicks(plugin);
      await warmUp();
      const { pending } = canvas.graphics.resources;
      const pipelinesSince = (count: number) => pending.trackedSince(count).filter((l) => l.startsWith('pipeline '));
      const illumination = { ...canvas.props.illumination, enabled: true };
      const before = pending.trackedCount;
      await canvas.prepare({ props: { illumination } });
      expect(pipelinesSince(before).join()).toContain('illumination-denoise');
      const prepared = pending.trackedCount;
      canvas.setProps({ illumination });
      await frame(true);
      await frame();
      // what a slow GPU comes to in a view that moves too
      const work = { rendersPerFrame: 1, refineSteps: 1, steps: 12, isQuarter: true };
      const tracing = getTracingPass(plugin)!;
      // (its memory is taken where it is needed)
      expect(tracing.quarterTarget.getWidth()).toBe(1);
      canvas.setProps({ illumination: { ...illumination, targetFps: 30 } });
      vi.spyOn(TraceQuality.prototype, 'next').mockImplementationOnce(() => work);
      await frame(true);
      expect(tracing.isQuarter).toBe(true);
      expect(tracing.quarterTarget.getWidth()).toBe(Size.width / 2);
      expect(pipelinesSince(prepared)).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });

  // its cells read by a program of their own (`dDensityGrid`), compiled as an object has a grid
  it('is prepared for a density grid before a frame has one, the frames without it as before', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size, { own: true });
    try {
      await showAtoms(plugin, BlackWhiteRed, {});
      const canvas = plugin.canvas3d!;
      canvas.setAttribs({ warmUp: false });
      const { frame, warmUp } = createTicks(plugin);
      await warmUp();
      const { pending } = canvas.graphics.resources;
      const tracesSince = (count: number) => pending.trackedSince(count).filter((l) => l.startsWith('pipeline trace'));
      const readsGrid = () => (getTracingPass(plugin) as any).traceRenderable.values.dDensityGrid.ref.value as boolean;
      expect(readsGrid()).toBe(false);

      const [{ state }] = canvas.getRenderObjects();
      const grid = {
        min: Vec3.create(-20, -20, -20),
        max: Vec3.create(20, 20, 20),
        dimensions: [1, 1, 1] as const,
        density: Float32Array.of(0.1),
      };
      setOccluderGrid(state, grid);
      const before = pending.trackedCount;
      await canvas.prepare();
      expect(tracesSince(before).length).toBe(1);
      const prepared = pending.trackedCount;
      setOccluderGrid(state, undefined);
      await frame(true);
      expect(readsGrid()).toBe(false);
      // hiding nothing (its object hidden): the program planned for
      setOccluderGrid(state, grid);
      state.visible = false;
      await frame(true);
      state.visible = true;
      expect(readsGrid()).toBe(true);
      // no frame waits for the other as grids go
      setOccluderGrid(state, undefined);
      await frame(true);
      expect(readsGrid()).toBe(true);
      expect(tracesSince(prepared)).toEqual([]);
      expect((canvas.graphics as WebGPUContext).takeErrors()).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });

  it('is traced without a density grid that comes to it until the program for one is compiled', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size, { own: true });
    try {
      await showAtoms(plugin, BlackWhiteRed, {});
      const canvas = plugin.canvas3d!;
      canvas.setAttribs({ warmUp: false });
      const { tick, warmUp } = createTicks(plugin);
      await warmUp();
      const { stats, resources } = canvas.graphics;
      const tracing = getTracingPass(plugin) as any;
      const history = () => tracing.h as TracingHistory;
      const [{ state }] = canvas.getRenderObjects();
      setOccluderGrid(state, {
        min: Vec3.create(-20, -20, -20),
        max: Vec3.create(20, 20, 20),
        dimensions: [1, 1, 1],
        density: Float32Array.of(0.1),
      });
      const skipped = stats.skippedDraws;
      const before = resources.pending.trackedCount;
      canvas.requestDraw();
      tick();
      tick();
      expect(resources.pending.trackedSince(before).some((l) => l.startsWith('pipeline trace'))).toBe(true);
      expect(history().readsGrid).toBe(false);
      // as without one, its thickness drawn
      expect(history().occluder).toBeUndefined();
      expect(stats.skippedDraws).toBe(skipped);
      await resources.pending.whenReady();
      // its settling asked for this frame
      tick();
      expect(history().readsGrid).toBe(true);
      expect(history().occluder).toBeDefined();
      expect(stats.skippedDraws).toBe(skipped);
    } finally {
      plugin.dispose();
    }
  });

  it('is an image rendered once where a density grid is first traced by it', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size, { own: true });
    try {
      await showAtoms(plugin, BlackWhiteRed, { enabled: false });
      const canvas = plugin.canvas3d!;
      const { frame, warmUp } = createTicks(plugin);
      await warmUp();
      const [{ state }] = canvas.getRenderObjects();
      setOccluderGrid(state, {
        min: Vec3.create(-20, -20, -20),
        max: Vec3.create(20, 20, 20),
        dimensions: [1, 1, 1],
        density: Float32Array.of(0.1),
      });
      await frame(true);
      const illumination = { ...canvas.props.illumination, enabled: true, maxIterations: 1 };
      // (no helpers: the scale's label is drawn with a canvas)
      const off = { name: 'off', params: {} } as const;
      const pass = canvas.getImagePass({ illumination, cameraHelper: { axes: off, scale: off } });
      const renderOnce = vi.spyOn(pass as any, 'renderOnce');
      await pass.render(SyncRuntimeContext);
      expect((pass as any).occluder?.current).toBeDefined();
      expect(renderOnce).toHaveBeenCalledTimes(1);
    } finally {
      plugin.dispose();
    }
  });

  describe('while it compiles', () => {
    afterEach(() => void vi.useRealTimers());

    async function showCompiled(enabled: boolean) {
      const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size, { own: true });
      await showAtoms(plugin, BlackWhiteRed, { enabled });
      const canvas = plugin.canvas3d!;
      canvas.setAttribs({ warmUp: false, idlePrecompile: false });
      const { tick, warmUp } = createTicks(plugin);
      await warmUp();
      let drawn = 0;
      canvas.didDraw.subscribe(() => (drawn += 1));
      /** the frames a requested draw gives, and the draws they lack */
      const draw = () => {
        const before = { drawn, skipped: canvas.graphics.stats.skippedDraws };
        canvas.requestDraw();
        tick();
        return { drawn: drawn - before.drawn, skipped: canvas.graphics.stats.skippedDraws - before.skipped };
      };
      const set = (illumination: Partial<IlluminationProps>) =>
        canvas.setProps({ illumination: { ...canvas.props.illumination, ...illumination } });
      const settle = async () => {
        await canvas.graphics.resources.pending.whenReady();
        await Promise.resolve();
      };
      return { plugin, canvas, draw, set, settle };
    }

    it('is not drawn: the view goes on without it, whole', async () => {
      const { plugin, canvas, draw, set, settle } = await showCompiled(false);
      try {
        const compile = holdPipelines(canvas.graphics);
        set({ enabled: true });
        for (let i = 0; i < 3; ++i) expect(draw()).toEqual({ drawn: 1, skipped: 0 });
        expect(canvas.accumulation?.done).toBe(0);
        expect(canvas.wantsFrames).toBe(true);
        // changed meanwhile: awaited still
        canvas.setProps({ transparentBackground: true });
        expect(draw()).toEqual({ drawn: 1, skipped: 0 });
        expect(canvas.accumulation?.done).toBe(0);
        compile();
        await settle();
        expect(draw()).toEqual({ drawn: 1, skipped: 0 });
        expect(canvas.accumulation?.done).toBe(1);
      } finally {
        plugin.dispose();
      }
    });

    it('turned off meanwhile, it does not come back', async () => {
      const { plugin, canvas, draw, set, settle } = await showCompiled(false);
      try {
        const compile = holdPipelines(canvas.graphics);
        set({ enabled: true });
        draw();
        set({ enabled: false });
        expect(canvas.accumulation).toBeUndefined();
        compile();
        await settle();
        expect(draw()).toEqual({ drawn: 1, skipped: 0 });
        expect(canvas.accumulation).toBeUndefined();
      } finally {
        plugin.dispose();
      }
    });

    /** the trace held back alone; frames asked for till one is drawn, none lacking a draw */
    const isTrace = (label: string) => label.startsWith('trace');
    async function drawWhole(draw: () => { drawn: number; skipped: number }) {
      // summed, not expected in the wait, which would try again
      let lacking = 0;
      await until(() => {
        const { drawn, skipped } = draw();
        lacking += skipped;
        return drawn > 0;
      });
      expect(lacking).toBe(0);
    }

    for (const name of ['an effect turned on with it', 'multi-sampling turned on meanwhile'] as const) {
      it(`the view without it is whole too: ${name}`, async () => {
        const { plugin, canvas, draw, set, settle } = await showCompiled(false);
        // no hold ends by its limit, however long the compiles take
        const clock = stepClock();
        try {
          const compile = holdPipelines(canvas.graphics, isTrace);
          const illumination = { ...canvas.props.illumination, enabled: true };
          if (name === 'an effect turned on with it') {
            const outline = { name: 'on', params: PD.getDefaultValues(OutlineParams) } as const;
            canvas.setProps({
              illumination,
              postprocessing: { ...canvas.props.postprocessing, enabled: true, outline },
            });
          } else {
            set({ enabled: true });
            await drawWhole(draw);
            canvas.setProps({ multiSample: { ...canvas.props.multiSample, mode: 'temporal' } });
          }
          for (let i = 0; i < 3; ++i) await drawWhole(draw);
          expect(canvas.accumulation?.done).toBe(0);
          compile();
          await settle();
          await drawWhole(draw);
          expect(canvas.accumulation?.done).toBe(1);
        } finally {
          await clock.stop();
          plugin.dispose();
        }
      });
    }

    it('waits for no other work than compiles', async () => {
      const { plugin, canvas, draw, set } = await showCompiled(false);
      const { pending } = canvas.graphics.resources;
      let loaded = () => {};
      try {
        void pending.track(new Promise<void>((resolve) => (loaded = resolve)), 'an image that takes long');
        set({ enabled: true });
        let lacking = 0;
        await until(() => {
          lacking += draw().skipped;
          return !!canvas.accumulation?.done;
        });
        expect(lacking).toBe(0);
      } finally {
        loaded();
        plugin.dispose();
      }
    });

    it('is drawn with what was added meanwhile', async () => {
      const { plugin, canvas, draw, set, settle } = await showCompiled(false);
      // no hold ends by its limit, however long the compiles take
      const clock = stepClock();
      try {
        const compile = holdPipelines(canvas.graphics, isTrace);
        set({ enabled: true });
        await drawWhole(draw);
        await addMoreAtoms(plugin, BlackWhiteRed, Coarse);
        await drawWhole(draw);
        expect(canvas.accumulation?.done).toBe(0);
        compile();
        await settle();
        await drawWhole(draw);
        expect(canvas.accumulation?.done).toBe(1);
      } finally {
        await clock.stop();
        plugin.dispose();
      }
    });

    it('changed while on, the last image stays for a moment, then the view goes on without it', async () => {
      const { plugin, canvas, draw, set, settle } = await showCompiled(false);
      try {
        set({ enabled: true });
        await settle();
        expect(draw()).toEqual({ drawn: 1, skipped: 0 });
        expect(canvas.accumulation?.done).toBe(1);
        const compile = holdPipelines(canvas.graphics);
        vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
        set({ bounces: canvas.props.illumination.bounces + 1 });
        expect(draw().drawn).toBe(0);
        vi.advanceTimersByTime(MaxFrameHoldMs);
        vi.useRealTimers();
        expect(draw()).toEqual({ drawn: 1, skipped: 0 });
        expect(canvas.accumulation?.done).toBe(0);
        compile();
        await settle();
        expect(draw()).toEqual({ drawn: 1, skipped: 0 });
        expect(canvas.accumulation?.done).toBe(1);
      } finally {
        plugin.dispose();
      }
    });
  });

  it('weighs an iteration by its rays', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
    try {
      // every frame is fast enough
      await showAtoms(plugin, BlackWhiteRed, { ...Climbing, targetFps: 1e-3 });
      await createTicks(plugin).warmUp();
      const loop = createLoop(plugin);
      await loop.rest();
      const averages = watchAverages(plugin.canvas3d!.graphics);
      const rays = watchRays();
      // the quality from its start
      plugin.renderer.canvas3dContext!.passes.illumination!.resetQuality();
      plugin.canvas3d!.requestDraw();
      for (let i = 0; i < 7; ++i) await loop.frame();
      // more after two that were
      expect(rays()).toEqual([1, 1, 1, 2, 2, 4, 4]);
      // each its rays' share of those so far: 1/1, 1/2, 1/3, 2/5, 2/7, 4/11, 4/15
      const traced = averages.filter((a) => a.startsWith('trace'));
      const shares = [1, 0.5, 0.333, 0.4, 0.286, 0.364, 0.267];
      expect(traced).toEqual(shares.map((share) => `trace ${share}`));
      expect(getSpreadRays(plugin)).toBe(15);
    } finally {
      plugin.dispose();
    }
  });

  it('traces an image at full quality from its first iteration on', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
    try {
      await showAtoms(plugin, BlackWhiteRed, { maxIterations: 2 });
      const { illumination } = plugin.canvas3d!.props;
      expect(illumination.targetFps).toBe(30);
      plugin.renderer.imagePass.setProps({ illumination });
      await plugin.getImageRaw(Size);
      const quality = watchQuality();
      await plugin.getImageRaw(Size);
      const { steps, refineSteps } = illumination;
      const full = { rendersPerFrame: illumination.rendersPerFrame[1], refineSteps, steps, isQuarter: false };
      expect(quality()).toEqual([full, full, full, full]);
    } finally {
      plugin.dispose();
    }
  });

  // 8 iterations of 2 jitter samples
  const multiSample = { mode: 'on', sampleLevel: 1, reduceFlicker: true, reuseOcclusion: true } as const;
  const illumination = { maxIterations: 3, rendersPerFrame: [1, 1] as [number, number], targetFps: 0 };

  it('composes an image of each jitter sample once, of all its iterations', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
    try {
      await showAtoms(plugin, BlackWhiteRed, illumination);
      plugin.renderer.imagePass.setProps({ multiSample, illumination: plugin.canvas3d!.props.illumination });
      await plugin.getImageRaw(Size);
      const averages = watchAverages(plugin.canvas3d!.graphics);
      const tolerances = watchTolerances();
      await plugin.getImageRaw(Size);
      expect(averages).toEqual([
        // the first iteration's image too: an image drawn by iterations has one to show from the start
        ...['trace 1', 'compose', 'sample 1', 'trace 0.5', 'trace 0.333', 'trace 0.25', 'compose', 'sample 1'],
        ...['trace 1', 'trace 0.5', 'trace 0.333', 'trace 0.25', 'compose', 'sample 0.5'],
      ]);
      // each as one of two, however far the image is
      const { denoiseTolerance } = plugin.canvas3d!.props.illumination;
      expect(tolerances()).toEqual([1, 4, 4].map((rays) => getDenoiseTolerance(denoiseTolerance, rays, 2)));
    } finally {
      plugin.dispose();
    }
  });

  it('shows the first jitter sample as it refines on a canvas, the others once complete', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
    try {
      await showAtoms(plugin, BlackWhiteRed, illumination);
      plugin.canvas3d!.setProps({ multiSample });
      const { frame, warmUp } = createTicks(plugin);
      await warmUp();
      const averages = watchAverages(plugin.canvas3d!.graphics);
      const tolerances = watchTolerances();
      await frame(true);
      for (let i = 1; i < 8; ++i) await frame();
      expect(averages).toEqual([
        ...['trace 1', 'compose', 'sample 1', 'trace 0.5', 'compose', 'sample 1'],
        ...['trace 0.333', 'compose', 'sample 1', 'trace 0.25', 'compose', 'sample 1'],
        ...['trace 1', 'trace 0.5', 'trace 0.333', 'trace 0.25', 'compose', 'sample 0.5'],
      ]);
      // each as one of those shown
      const { denoiseTolerance } = plugin.canvas3d!.props.illumination;
      const shown = [1, 2, 3, 4].map((rays) => getDenoiseTolerance(denoiseTolerance, rays, 1));
      expect(tolerances()).toEqual([...shown, getDenoiseTolerance(denoiseTolerance, 4, 2)]);
      // the rays' directions are spread over both samples
      expect(getSpreadRays(plugin)).toBe(8);
    } finally {
      plugin.dispose();
    }
  });

  it('waits for the GPU at rest, and shows a view taken over next', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
    try {
      const canvas = plugin.canvas3d!;
      await showAtoms(plugin, BlackWhiteRed, { ...Climbing, targetFps: 30 });
      await createTicks(plugin).warmUp();
      await canvas.graphics.waitForGpuCommandsComplete();
      const loop = createLoop(plugin, true);
      const rays = watchRays();
      /** the frames traced by `n` ticks of the loop */
      const drawn = (n: number) => {
        const before = rays().length;
        for (let i = 0; i < n; ++i) loop.tick();
        return rays().length - before;
      };
      const move = () => {
        const { position } = canvas.camera.state;
        canvas.camera.setState({ position: Vec3.create(position[0] + 1, position[1], position[2]) }, 0);
      };

      canvas.requestDraw();
      expect(drawn(1)).toBe(1);
      // the next iteration once that frame ended
      expect(drawn(3)).toBe(0);
      expect(canvas.wantsFrames).toBe(true);
      await loop.end();
      expect(drawn(3)).toBe(1);

      // a view that moves does not wait for the iteration, but for all but one of its own frames
      move();
      expect(drawn(1)).toBe(1);
      move();
      expect(drawn(3)).toBe(0);
      // no move is lost: drawn once there is room
      await loop.end();
      expect(drawn(3)).toBe(1);
      await loop.end();
      await loop.end();

      // a view moved by a host in a frame is a new one
      const sub = canvas.frameStarted.subscribe(() => {
        sub.unsubscribe();
        move();
        canvas.camera.update();
      });
      expect(drawn(3)).toBe(2);
      // a drawing buffer sized anew is empty: drawn at once
      (canvas.graphics as WebGPUContext).setDrawingBufferSize(48, 48);
      canvas.handleResize();
      expect(drawn(1)).toBe(1);
      while (loop.unfinished) await loop.end();

      // a loop whose ticks are synchronous says that they may wait
      canvas.requestDraw();
      expect(drawn(1)).toBe(1);
      const before = rays().length;
      loop.tick({ isSynchronous: true, mayWait: true });
      expect(rays().length).toBe(before);
      // a caller that does not has every frame, one without a frame rate to reach too
      for (let i = 0; i < 3; ++i) loop.tick({ isSynchronous: true });
      expect(rays().length - before).toBe(3);
      const { illumination } = canvas.props;
      canvas.setProps({ illumination: { ...illumination, targetFps: 0 } });
      expect(drawn(3)).toBe(3);
    } finally {
      plugin.dispose();
    }
  });

  it('traces by the times of its iterations alone, from the start for another model', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
    try {
      const canvas = plugin.canvas3d!;
      await showAtoms(plugin, BlackWhiteRed, { ...Climbing, targetFps: 1e-3 });
      await createTicks(plugin).warmUp();
      const loop = createLoop(plugin);
      const rays = watchRays();
      await loop.rest();
      expect(rays().at(-1)).toBe(4);
      // a view that moves goes on with it
      canvas.requestDraw();
      await loop.frame();
      expect(rays().at(-1)).toBe(4);

      // marks drawn over the image are no iterations
      await loop.rest();
      const times = vi.spyOn(getHistory(plugin).quality, 'takeTimer');
      canvas.mark({ loci: EveryLoci }, MarkerAction.Highlight);
      await loop.frame();
      expect(times.mock.results.map((r) => r.value)).toEqual([undefined]);

      await plugin.clear();
      const before = rays().length;
      await showAtoms(plugin, BlackWhiteRed, { ...Climbing, targetFps: 1e-3 });
      await createTicks(plugin).warmUp();
      expect(rays()[before]).toBe(1);
    } finally {
      plugin.dispose();
    }
  });

  for (const [name, view, pixels] of ReadViews) {
    // (one of them in the quick lane: a hover, the most frequent)
    const tags = name === 'marked at rest' ? [] : ['medium' as const];
    it(`marks by the depth of what was traced, the scene not drawn again: ${name}`, { tags }, async () => {
      const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
      try {
        expectReadDepth((await traceMarked(plugin, view))!, pixels);
      } finally {
        plugin.dispose();
      }
    });
  }

  it('hides no marks behind what is transparent enough, as without illumination', { tags: ['medium'] }, async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
    try {
      expectSeenThrough((await traceMarked(plugin, SeenThrough))!);
    } finally {
      plugin.dispose();
    }
  });

  it('marks an image by the depth of each sample', { tags: ['medium'] }, async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
    try {
      expectImageMarked((await traceMarkedImage(plugin))!);
    } finally {
      plugin.dispose();
    }
  });

  it('draws the scene again for marking where the pointer is in its depth', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
    try {
      expect((await traceMarked(plugin, { pointer: true }))!.isDrawnAgain).toBe(true);
    } finally {
      plugin.dispose();
    }
  });
});
