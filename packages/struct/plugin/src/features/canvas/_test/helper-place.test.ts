/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { CameraHelperParams } from '@molstar/graphics/canvas3d/helper/camera-helper';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { fakeImagePass, withImagePass } from '../../export/_test/fake-pass.js';
import { type SceneTestPlugin, sceneTestPlugin } from '../../../models/_test/scene-fixture.js';
import { helperAtBottom, raisedHelper } from '../helper-place.js';
import { standInCanvasHost } from './stand-in.js';

// The camera's helper at the canvas's bottom edge (plugin › Canvas › Look and device): what room it takes, and drawn
// further up while something lies there, in no setting and no image.

const Defaults = PD.getDefaultValues(CameraHelperParams);

describe('helperAtBottom', () => {
  it('the axes in the left corner, the scale line at the middle, by their params', () => {
    expect(helperAtBottom(Defaults)).toEqual({
      left: { width: 83, height: 83 },
      middle: { width: 120, height: 42 },
    });
  });

  it('elsewhere or off, no room; moved, more of it', () => {
    const on = Defaults.axes as { name: 'on'; params: Record<string, unknown> };
    expect(helperAtBottom({ axes: { ...on, params: { ...on.params, location: 'top-left' } } })).toEqual({});
    expect(helperAtBottom({ axes: { name: 'off', params: {} }, scale: { name: 'off', params: {} } })).toEqual({});
    const moved = { ...on.params, location: 'bottom-right', locationOffsetX: 10, locationOffsetY: 20 };
    expect(helperAtBottom({ axes: { ...on, params: moved } })).toEqual({ right: { width: 93, height: 103 } });
  });

  it('raised and back is the same', () => {
    const raise = { left: 40, middle: 12, right: 0 };
    const up = raisedHelper(Defaults, raise);
    expect([(up.axes.params as any).locationOffsetY, (up.scale!.params as any).locationOffsetY]).toEqual([40, 12]);
    expect(raisedHelper(up, raise, -1)).toEqual(Defaults);
  });
});

describe('the canvas', () => {
  let p: SceneTestPlugin;
  beforeAll(async () => {
    p = await sceneTestPlugin();
  });
  afterAll(() => p.dispose());

  it('draws the helper further up, the setting as it was; an image has it on its edge', async () => {
    const fake = fakeImagePass();
    await p.plugin.attachCanvas(withImagePass(standInCanvasHost(), fake).host);
    await p.plugin.settle();
    const helper = () => p.engine.canvas3d!.props.camera.helper as any;
    const saved = JSON.stringify(p.plugin.models.settings.device.value.cameraHelper);
    p.plugin.models.canvas.setHelperRaise({ left: 0, middle: 40, right: 0 });
    await p.plugin.settle();
    expect([helper().axes.params.locationOffsetY, helper().scale.params.locationOffsetY]).toEqual([0, 40]);
    expect(JSON.stringify(p.plugin.models.settings.device.value.cameraHelper)).toBe(saved);
    const frames = await p.models.export.frames({
      size: { width: 64, height: 48 },
      overlays: { axes: true, scale: true },
    });
    await frames.frame();
    expect((fake.props.at(-1)!.cameraHelper as any).scale.params.locationOffsetY).toBe(0);
    p.plugin.models.canvas.setHelperRaise({ left: 0, middle: 0, right: 0 });
    await p.plugin.settle();
    expect(helper().scale.params.locationOffsetY).toBe(0);
  });
});
