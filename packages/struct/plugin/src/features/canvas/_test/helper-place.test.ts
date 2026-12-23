/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { CameraHelperParams } from '@molstar/graphics/canvas3d/helper/camera-helper';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { fakeImagePass, withImagePass } from '../../export/_test/fake-pass.js';
import { type SceneTestPlugin, sceneTestPlugin } from '../../../models/_test/scene-fixture.js';
import { helperAtBottom, raisedHelper } from '../helper-place.js';
import type { Canvas3DProps } from '@molstar/graphics/canvas3d/canvas3d';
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

  it('raised, each part by its place; at rest, as it was', () => {
    const raise = { left: 40, middle: 12, right: 0 };
    const up = raisedHelper(Defaults, raise);
    expect([(up.axes.params as any).locationOffsetY, (up.scale!.params as any).locationOffsetY]).toEqual([40, 12]);
    expect(raisedHelper(Defaults, { left: 0, middle: 0, right: 0 })).toEqual(Defaults);
  });
});

describe('the canvas', () => {
  let p: SceneTestPlugin;
  beforeAll(async () => {
    p = await sceneTestPlugin();
  });
  afterAll(() => p.dispose());

  /** The canvas with what it was last told to draw: its props as the plugin reads them say no raise. */
  async function attached() {
    const fake = fakeImagePass();
    const canvas = standInCanvasHost();
    const drawn: Canvas3DProps[] = [];
    // under the plugin's own: what reaches the canvas
    const write = canvas.canvas3d.setProps;
    const read = Object.getOwnPropertyDescriptor(canvas.canvas3d, 'props')!.get!;
    canvas.canvas3d.setProps = (p) => {
      write.call(canvas.canvas3d, p);
      drawn.push(read.call(canvas.canvas3d));
    };
    await p.plugin.attachCanvas(withImagePass(canvas, fake).host);
    await p.plugin.settle();
    const ys = (h: any) => [h.axes.params.locationOffsetY, h.scale.params.locationOffsetY];
    return {
      fake,
      /** Where the axes and the scale line are drawn, and where the canvas's props say they are. */
      drawn: () => ys(drawn.at(-1)!.camera.helper),
      said: () => ys(p.engine.canvas3d!.props.camera.helper),
      ys,
      raise: async (middle: number, left = 0) => {
        p.plugin.models.canvas.setHelperRaise({ left, middle, right: 0 });
        await p.plugin.settle();
      },
    };
  }
  let c: Awaited<ReturnType<typeof attached>>;
  beforeAll(async () => {
    c = await attached();
  });
  afterEach(() => c.raise(0));

  it('draws the helper further up, no setting and none of its props saying so', async () => {
    const saved = JSON.stringify(p.plugin.models.settings.device.value.cameraHelper);
    await c.raise(40, 12);
    expect(c.drawn()).toEqual([12, 40]);
    expect(c.said()).toEqual([0, 0]);
    expect(JSON.stringify(p.plugin.models.settings.device.value.cameraHelper)).toBe(saved);
    await c.raise(0);
    expect(c.drawn()).toEqual([0, 0]);
  });

  it('writes nothing else: a scene that spins by its own (a MolViewSpec scene) spins on', async () => {
    const spin = { name: 'spin' as const, params: { axis: Vec3.create(0, -1, 0), speed: 0.1 } };
    p.engine.setCanvas3DProps({ trackball: { ...p.engine.canvas3d!.props.trackball, animate: spin } });
    await c.raise(40);
    expect(p.engine.canvas3d!.props.trackball.animate).toEqual(spin);
  });

  it('no snapshot holds a raise; a snapshot, a reset or a frame of an animation keeps the one there is', async () => {
    await c.raise(40);
    const snapshot = p.engine.state.getSnapshot({ canvas3d: true } as never);
    expect(c.ys(snapshot.canvas3d!.props!.camera.helper)).toEqual([0, 0]);
    p.engine.resetCanvas3DProps();
    expect(c.drawn()).toEqual([0, 40]);
    await p.engine.state.setSnapshot(snapshot);
    await p.plugin.settle();
    expect(c.drawn()).toEqual([0, 40]);
    // a frame writes the canvas itself, and says nothing
    p.engine.canvas3d!.setProps(snapshot.canvas3d!.props!);
    expect(c.drawn()).toEqual([0, 40]);
    p.engine.canvas3d!.setProps((q) => void ((q.camera.helper.scale as any).params.locationOffsetY = 5));
    expect([c.drawn(), c.said()]).toEqual([
      [0, 45],
      [0, 5],
    ]);
    p.engine.resetCanvas3DProps();
    await c.raise(0);
    expect(c.drawn()).toEqual([0, 0]);
  });

  it('an image is the same with something over the canvas and with nothing, after a reset too', async () => {
    const image = async () => {
      const frames = await p.models.export.frames({
        size: { width: 64, height: 48 },
        overlays: { axes: true, scale: true },
      });
      await frames.frame();
      return JSON.stringify(c.fake.props.at(-1));
    };
    p.engine.resetCanvas3DProps();
    const bare = await image();
    await c.raise(40, 12);
    expect(await image()).toBe(bare);
    p.engine.resetCanvas3DProps();
    expect(await image()).toBe(bare);
    expect(c.drawn()).toEqual([12, 40]);
  });
});
