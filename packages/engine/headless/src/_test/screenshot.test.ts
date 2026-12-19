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
import { HeadlessScreenshotHelper, type HeadlessScreenshotHelperOptions } from '@molstar/engine-headless/screenshot';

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

/** what the helper asks of an image pass: its props, kept as given */
function createImagePass(given: object = {}) {
  const props: Record<string, unknown> = { marking: { enabled: true }, ...given };
  return { props, setSize: vi.fn(), setProps: vi.fn((p: object) => void Object.assign(props, p)) };
}

describe('HeadlessScreenshotHelper', () => {
  it("draws an image with the canvas's marking as it is then, unless one is set on the image pass", async () => {
    const marking = { enabled: true, edgeWidth: 0.002 };
    const canvas3d = {
      effects: new EffectList([]),
      props: { postprocessing: {}, marking },
      getImagePass: (props: object) => createImagePass(props),
      commit: vi.fn(),
    } as unknown as Canvas3D;
    const create = (options?: HeadlessScreenshotHelperOptions) => {
      const helper = new HeadlessScreenshotHelper({}, { width: 4, height: 4 }, canvas3d, options);
      Object.assign(helper, { getImageData: async () => ({ data: new Uint8ClampedArray(64), width: 4, height: 4 }) });
      const take = async () => {
        await helper.getImageRaw(undefined as never);
        return helper.imagePass.props.marking;
      };
      return { helper, take };
    };
    const { helper, take } = create();
    expect(await take()).toEqual(marking);
    marking.enabled = false;
    expect(await take()).toEqual(marking);

    // set after images were taken: kept by every later one
    const own = { enabled: true, edgeWidth: 0.01 } as never;
    helper.imagePass.setProps({ marking: own });
    expect(await take()).toBe(own);
    expect(await take()).toBe(own);
    // set before the first, and given with the options
    const before = create();
    before.helper.imagePass.setProps({ marking: own });
    expect(await before.take()).toBe(own);
    expect(await create({ imagePass: { marking: own } }).take()).toBe(own);
  });

  it("draws an image with the canvas's effects not built in, an override merged into them", async () => {
    const on = { name: 'on', params: { strength: 2 } };
    const imagePass = createImagePass();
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
