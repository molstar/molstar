/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { createRequire } from 'node:module';
import { afterAll, beforeAll, beforeEach, describe, expect, it, type TestContext } from 'vitest';
import { Color } from '@molstar/core/util/color';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { expectDenoised, expectFilled } from './denoised-light.js';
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

const require = createRequire(import.meta.url);
let glModule: typeof import('gl') | undefined;
try {
  glModule = require('gl') as typeof import('gl');
  if (!glModule(1, 1)) glModule = undefined;
} catch {
  glModule = undefined;
}

// the shaders are written twice (GLSL, WGSL): what `webgpu-illumination` holds of the WGSL ones, of the GLSL ones
describe.skipIf(!glModule)('illumination on WebGL', { tags: ['medium'] }, () => {
  // one for all: compiling is most of their time
  let plugin: HeadlessPluginContext;

  beforeAll(async () => {
    plugin = await HeadlessPluginContext.create({ gl: glModule! }, DefaultPluginSpec(), { width: 64, height: 64 });
  });

  beforeEach(() => plugin.clear());

  afterAll(() => plugin?.dispose());

  const skip = (ctx: TestContext) => ctx.skip('no illumination on this WebGL context');

  for (const shadowEnable of [false, true]) {
    it(`does not occlude a lone atom by itself, shadows ${shadowEnable ? 'on' : 'off'}`, async (ctx) => {
      const atom = { position: [0, 0, 0], color: Color(0x804020) } as const;
      const [pixels] = (await traceAtoms(plugin, [atom], { rays: 8, shadowEnable })) ?? skip(ctx);
      expectUnoccluded(pixels);
    });
  }

  it('stays on where props change or objects are added while other work is pending', async (ctx) => {
    await traceAtoms(plugin, BlackWhiteRed, { rays: 1, denoise: true });
    const canvas = plugin.canvas3d!;
    if (!canvas.accumulation) skip(ctx);
    const { tick } = createTicks(plugin);
    const draw = () => {
      canvas.requestDraw();
      tick();
    };
    let loaded = () => {};
    const loading = new Promise<void>((resolve) => (loaded = resolve));
    try {
      // drawn without it before: what that draws with is there
      for (const enabled of [false, true]) {
        canvas.setProps({ illumination: { ...canvas.props.illumination, enabled } });
        for (let i = 0; i < 3; ++i) draw();
      }
      expect(canvas.accumulation!.done).toBeGreaterThan(0);
      void canvas.graphics.resources.pending.track(loading, 'an image that takes long');
      canvas.setProps({ transparentBackground: !canvas.props.transparentBackground });
      draw();
      expect(canvas.accumulation!.done).toBeGreaterThan(0);
    } finally {
      loaded();
    }
  });

  it('does not occlude a lone atom by its own facets where its mesh is coarse', async (ctx) => {
    const atom = { position: [0, 0, 0], color: Color(0x804020) } as const;
    const options = { rays: 32, closer: true, shadowEnable: true, typeParams: Coarse };
    const [pixels] = (await traceAtoms(plugin, [atom], options)) ?? skip(ctx);
    expectFacetsUnoccluded(pixels);
  });

  it('casts a shadow on a coarse mesh as on what it stands for', async (ctx) => {
    expectHiddenByRidge(plugin, (await traceRidge(plugin)) ?? skip(ctx));
  });

  it('leaves no dark line where atoms meet', async (ctx) => {
    const options = { rays: 64, closer: true, shadowEnable: false };
    expectLitContact(plugin, Bonded, (await traceAtoms(plugin, Bonded, options)) ?? skip(ctx));
  });

  for (const view of [undefined, PartOfCanvas]) {
    const where = view ? ', in a view of part of the canvas' : '';
    it(`lights a surface by each light that reaches it${where}`, async (ctx) => {
      const options = { rays: 64, closer: true, lights: SideLights, shadowEnable: true, bounces: 1, view };
      expectLitByEachLight(plugin, Valley, (await traceAtoms(plugin, Valley, options)) ?? skip(ctx));
    });
  }

  it('takes the shadows of strong lights off the light, not off what is shown of it', async (ctx) => {
    const options = { rays: 64, closer: true, lights: StrongLights, shadowEnable: true, bounces: 1 };
    expectLitByEachLight(plugin, LightValley, (await traceAtoms(plugin, LightValley, options)) ?? skip(ctx));
  });

  it('keeps what a ray hits beside an outline', async (ctx) => {
    expectLitScattered(plugin, (await traceScattered(plugin)) ?? skip(ctx));
  });

  for (const steps of [9, 2]) {
    it(`finds what hides a light from a pixel far off, by ${steps} steps a ray`, async (ctx) => {
      expectHiddenFromLights(plugin, (await traceApart(plugin, steps)) ?? skip(ctx), steps);
    });
  }

  it('casts no shadow of a light on what is drawn unlit', async (ctx) => {
    const options = { rays: 64, closer: true, lights: SideLights, shadowEnable: true, typeParams: Unlit };
    expectLitContact(plugin, Bonded, (await traceAtoms(plugin, Bonded, options)) ?? skip(ctx));
  });

  it('reflects as much light onto a surface as paths cast at the others bring', async (ctx) => {
    expectReflected(plugin, (await traceBowl(plugin)) ?? skip(ctx));
  });

  it('takes a surface that a ray meets from behind for its back', async (ctx) => {
    expectDarkBacks(plugin, (await traceBetween(plugin)) ?? skip(ctx));
  });

  it('takes no light off the sides of surfaces that the image does not show', async (ctx) => {
    expectDarkSides(plugin, (await traceLayers(plugin)) ?? skip(ctx));
  });

  it('gives reflected light the color of the surface it falls on', async (ctx) => {
    expectReceiverColored((await traceAtoms(plugin, BlackWhiteRed, { rays: 32 })) ?? skip(ctx));
  });

  it('shows what a surface gives off once, however much covers it', async (ctx) => {
    expectEmittedOnce(plugin, (await traceEmitter(plugin)) ?? skip(ctx));
  });

  it('shows what gives off light brighter than white in linear light', async (ctx) => {
    expectOverWhite((await traceOverWhite(plugin)) ?? skip(ctx));
  });

  it('leaves less noise than random rays would', async (ctx) => {
    expectSpread((await traceNoise(plugin)) ?? skip(ctx));
  });

  it('denoises an image, of one ray a pixel and of many', async (ctx) => {
    expectDenoisedImage((await traceDenoised(plugin)) ?? skip(ctx));
  });

  for (const [name, view, pixels] of ReadViews) {
    it(`marks by the depth of what was traced, the scene not drawn again: ${name}`, async (ctx) => {
      expectReadDepth((await traceMarked(plugin, view)) ?? skip(ctx), pixels);
    });
  }

  it('hides no marks behind what is transparent enough, as without illumination', async (ctx) => {
    expectSeenThrough((await traceMarked(plugin, SeenThrough)) ?? skip(ctx));
  });

  it('marks an image by the depth of each sample', async (ctx) => {
    expectImageMarked((await traceMarkedImage(plugin)) ?? skip(ctx));
  });

  it('draws the scene again for marking where the pointer is in its depth', async (ctx) => {
    expect(((await traceMarked(plugin, { pointer: true })) ?? skip(ctx)).isDrawnAgain).toBe(true);
  });

  for (const view of [undefined, PartOfCanvas]) {
    it(`traces one pixel in four for a view that moves${view ? ' in part of the canvas' : ''}`, async (ctx) => {
      expectFilledIn((await traceFilled(plugin, view)) ?? skip(ctx));
    });
  }

  for (const mode of ['perspective', 'orthographic'] as const) {
    it(`finds the surfaces that a ray may meet in cells of any size, ${mode}`, async (ctx) => {
      await plugin.init();
      if (!getTracingPass(plugin)) skip(ctx);
      await expectRanges(plugin.canvas3d!.graphics, mode);
    });

    it(`fills in the light of pixels not traced along a surface, not past it, ${mode}`, async (ctx) => {
      await plugin.init();
      if (!getTracingPass(plugin)) skip(ctx);
      await expectFilled(plugin.canvas3d!.graphics, mode);
    });

    it(`denoises along a surface, not past it, ${mode}`, async (ctx) => {
      await plugin.init();
      if (!getTracingPass(plugin)) skip(ctx);
      await expectDenoised(plugin.canvas3d!.graphics, mode);
    });
  }
});
