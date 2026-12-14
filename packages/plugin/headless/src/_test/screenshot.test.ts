/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import type { Canvas3D } from '@molstar/graphics/canvas3d/canvas3d';
import type { ScreenEffect } from '@molstar/graphics/canvas3d/effects/effect';
import { EffectList } from '@molstar/graphics/canvas3d/effects/effect-list';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { HeadlessScreenshotHelper, type HeadlessScreenshotHelperOptions } from '@molstar/plugin-headless/screenshot';

/** an effect not built in, on/off as Mol*'s own */
const Glow: ScreenEffect = {
  id: 'glow',
  param: PD.MappedStatic('off', { on: PD.Group({ strength: PD.Numeric(1) }), off: PD.Group({}) }),
  stage: 'look',
  order: 0,
  reads: [],
  programs: [],
  isEnabled: () => true,
  create: () => ({ plan() {}, setSize() {}, getByteCount: () => 0, dispose() {} }),
};

describe('HeadlessScreenshotHelper', () => {
  it("draws an image with the canvas's marking as it is then, unless the images have their own", async () => {
    const marking = { enabled: true, edgeWidth: 0.002 };
    const imagePass = { setSize: vi.fn(), setProps: vi.fn() };
    const canvas3d = {
      effects: new EffectList([]),
      props: { postprocessing: {}, marking },
      getImagePass: () => imagePass,
      commit: vi.fn(),
    } as unknown as Canvas3D;
    const take = async (options?: HeadlessScreenshotHelperOptions) => {
      const helper = new HeadlessScreenshotHelper({}, { width: 4, height: 4 }, canvas3d, options);
      Object.assign(helper, { getImageData: async () => ({ data: new Uint8ClampedArray(64), width: 4, height: 4 }) });
      await helper.getImageRaw(undefined as never);
      return imagePass.setProps.mock.lastCall![0].marking;
    };
    expect(await take()).toEqual(marking);
    marking.enabled = false;
    expect(await take()).toEqual(marking);
    // the image pass keeps what it was made with
    expect(await take({ imagePass: { marking: { enabled: true } as never } })).toBeUndefined();
  });

  it("draws an image with the canvas's effects not built in, an override merged into them", async () => {
    const on = { name: 'on', params: { strength: 2 } };
    const imagePass = { setSize: vi.fn(), setProps: vi.fn() };
    const canvas3d = {
      effects: new EffectList([Glow]),
      props: { postprocessing: { enabled: true, glow: on } },
      getImagePass: () => imagePass,
      commit: vi.fn(),
    } as unknown as Canvas3D;
    const helper = new HeadlessScreenshotHelper({}, { width: 4, height: 4 }, canvas3d);
    // the drawing itself not of the test (a private method)
    Object.assign(helper, { getImageData: async () => ({ data: new Uint8ClampedArray(64), width: 4, height: 4 }) });

    await helper.getImageRaw(undefined as never, undefined, { enabled: true });
    expect(imagePass.setProps.mock.lastCall![0].postprocessing.glow).toEqual(on);
    const strong = { name: 'on', params: { strength: 3 } };
    await helper.getImageRaw(undefined as never, undefined, { glow: strong } as never);
    expect(imagePass.setProps.mock.lastCall![0].postprocessing.glow).toEqual(strong);
  });
});
