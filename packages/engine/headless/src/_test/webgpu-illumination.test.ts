/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { Subject } from 'rxjs';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { defaultCanvas3DParams } from '@molstar/engine-headless/screenshot';
import { BloomPass } from '@molstar/graphics/canvas3d/passes/bloom';
import { DenoisePass, getDenoiseTolerance } from '@molstar/graphics/canvas3d/passes/denoise';
import { ImagePass } from '@molstar/graphics/canvas3d/passes/image';
import { OutlinePass } from '@molstar/graphics/canvas3d/passes/outline';
import { BloomParams, type IlluminationProps, OutlineParams } from '@molstar/graphics/canvas3d/passes/params';
import type { TracingHistory } from '@molstar/graphics/canvas3d/passes/tracing';
import { TracingPass } from '@molstar/graphics/canvas3d/passes/tracing';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { expectDenoised } from './denoised-light.js';
import {
  BlackWhiteRed,
  Bonded,
  Coarse,
  createTicks,
  expectDarkBacks,
  expectDarkSides,
  expectDenoisedImage,
  expectEmittedOnce,
  expectFacetsUnoccluded,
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
  traceLayers,
  traceNoise,
  traceOverWhite,
  traceRidge,
  traceScattered,
  Unlit,
  Valley,
} from './traced-light.js';
import { expectRanges } from './traced-ranges.js';
import { createWebGPUPlugin } from './webgpu-plugin.js';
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

/** how far the rays of a pixel are in the sequence that spreads their directions */
function getSpreadRays(plugin: HeadlessPluginContext): number {
  return (getTracingPass(plugin) as unknown as { h: TracingHistory }).h.allRays;
}

afterEach(() => {
  vi.useRealTimers();
  vi.restoreAllMocks();
});

describe.skipIf(!WebGPU.module)('illumination on WebGPU', () => {
  for (const shadowEnable of [false, true]) {
    it(`does not occlude a lone atom by itself, shadows ${shadowEnable ? 'on' : 'off'}`, async () => {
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

  it('casts a shadow on a coarse mesh as on what it stands for', async () => {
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
    it(`lights a surface by each light that reaches it${where}`, async () => {
      const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
      try {
        const options = { rays: 64, closer: true, lights: SideLights, shadowEnable: true, bounces: 1, view };
        expectLitByEachLight(plugin, Valley, (await traceAtoms(plugin, Valley, options))!);
      } finally {
        plugin.dispose();
      }
    });
  }

  it('takes the shadows of strong lights off the light, not off what is shown of it', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
    try {
      const options = { rays: 64, closer: true, lights: StrongLights, shadowEnable: true, bounces: 1 };
      expectLitByEachLight(plugin, LightValley, (await traceAtoms(plugin, LightValley, options))!);
    } finally {
      plugin.dispose();
    }
  });

  it('keeps what a ray hits beside an outline', async () => {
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
      await showAtoms(plugin, BlackWhiteRed, { maxIterations: 5, ignoreOutline: false });
      const { postprocessing } = canvas.props;
      const outline = { name: 'on' as const, params: PD.getDefaultValues(OutlineParams) };
      const bloom = {
        name: 'on' as const,
        params: { ...PD.getDefaultValues(BloomParams), mode: 'luminosity' as const, threshold: 0 },
      };
      canvas.setProps({ postprocessing: { ...postprocessing, enabled: true, outline, bloom } });
      const { frame, warmUp } = createTicks(plugin);
      await warmUp();
      const passes = [OutlinePass, BloomPass].map((pass) => vi.spyOn(pass.prototype, 'render'));
      /** how often each drew in `iterations` from here on, the first of a new image where `anew` */
      const draws = async (iterations: number, anew: boolean) => {
        for (const pass of passes) pass.mockClear();
        for (let i = 0; i < iterations; ++i) await frame(anew && i === 0);
        return passes.map((pass) => pass.mock.calls.filter(([b]) => b.drawing).length);
      };
      expect(await draws(4, true)).toEqual([1, 1]);
      expect(await draws(4, false)).toEqual([0, 0]);
      expect(await draws(2, true)).toEqual([1, 1]);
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

  it('casts no shadow of a light on what is drawn unlit', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
    try {
      const options = { rays: 64, closer: true, lights: SideLights, shadowEnable: true, typeParams: Unlit };
      expectLitContact(plugin, Bonded, (await traceAtoms(plugin, Bonded, options))!);
    } finally {
      plugin.dispose();
    }
  });

  it('reflects as much light onto a surface as paths cast at the others bring', async () => {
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

  it('takes no light off the sides of surfaces that the image does not show', async () => {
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

  it('shows what a surface gives off once, however much covers it', async () => {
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

  for (const mode of ['perspective', 'orthographic'] as const) {
    it(`finds the surfaces that a ray may meet in cells of any size, ${mode}`, async () => {
      const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
      try {
        await plugin.init();
        await expectRanges(plugin.canvas3d!.graphics, mode);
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
      expect(pipelinesSince(prepared)).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });

  it('weighs an iteration by its rays', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size);
    try {
      // every frame is fast enough
      await showAtoms(plugin, BlackWhiteRed, { ...Climbing, targetFps: 1e-3 });
      const { frame, warmUp } = createTicks(plugin);
      await warmUp();
      const averages = watchAverages(plugin.canvas3d!.graphics);
      const rays = watchRays();
      // the quality from its start
      plugin.renderer.canvas3dContext!.passes.illumination!.resetQuality();
      await frame(true);
      for (let i = 1; i < 5; ++i) await frame();
      expect(rays()).toEqual([1, 2, 3, 4, 4]);
      // each its rays' share of those so far: 1/1, 2/3, 3/6, 4/10, 4/14
      const traced = averages.filter((a) => a.startsWith('trace'));
      expect(traced).toEqual(['trace 1', 'trace 0.667', 'trace 0.5', 'trace 0.4', 'trace 0.286']);
      expect(getSpreadRays(plugin)).toBe(14);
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
      const full = { rendersPerFrame: illumination.rendersPerFrame[1], refineSteps, steps };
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

  it('keeps its quality over a wait, not over a slow frame', async () => {
    const release = 10;
    const canvasProps = { ...defaultCanvas3DParams(), userInteractionReleaseMs: release };
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), Size, { canvas: canvasProps });
    try {
      await showAtoms(plugin, BlackWhiteRed, { ...Climbing, targetFps: 30 });
      const canvas = plugin.canvas3d!;
      const { tick, frame, warmUp } = createTicks(plugin);
      await warmUp();
      // the clock of the frame times (`now`)
      vi.useFakeTimers({ toFake: ['hrtime'], now: 1000 });
      const rays = watchRays();
      /** the rays of the iteration drawn `ms` after the last */
      const after = async (ms: number) => {
        const drawn = rays().length;
        vi.advanceTimersByTime(ms);
        await frame();
        expect(rays().length).toBe(drawn + 1);
        return rays().at(-1);
      };
      await frame(true);
      for (let i = 0; i < 4; ++i) await after(10);
      expect(rays().at(-1)).toBe(4);

      // held back by an interaction, the canvas ticking on
      const drawn = rays().length;
      (canvas.input.interactionEnd as Subject<undefined>).next(undefined);
      for (let i = 0; i < 5; ++i) {
        vi.advanceTimersByTime(200);
        tick();
      }
      expect(rays().length).toBe(drawn);
      await new Promise((resolve) => setTimeout(resolve, 5 * release));
      expect(await after(10)).toBe(4);

      // the canvas paused
      canvas.pause(true);
      vi.advanceTimersByTime(1000);
      canvas.resume();
      expect(await after(10)).toBe(4);

      // the page hidden or busy, which nobody tells
      expect(await after(1000)).toBe(4);
      expect(await after(10)).toBe(4);

      // slow frames, from the second on
      expect(await after(100)).toBe(4);
      expect(await after(100)).toBe(1);
    } finally {
      plugin.dispose();
    }
  });
});
