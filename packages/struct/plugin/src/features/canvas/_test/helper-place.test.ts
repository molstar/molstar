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
import { DeviceParams } from '../device.js';
import { inkOn } from '../helper-ink.js';
import { helperAtBottom, raisedHelper } from '../helper-place.js';
import type { Canvas3DProps } from '@molstar/graphics/canvas3d/canvas3d';
import { standInCanvasHost } from './stand-in.js';

// The camera's helper at the canvas's bottom edge (plugin › Canvas › Look and device): what room it takes, and drawn
// further up while something lies there, in no setting and no image.

const Defaults = PD.getDefaultValues(CameraHelperParams);
const Placed = DeviceParams.cameraHelper.defaultValue as any;
const Rest = Placed.axes.params.locationOffsetY as number;

describe('helperAtBottom', () => {
  it('the axes in the left corner, by their params', () => {
    expect(helperAtBottom(Defaults)).toEqual({ left: { width: 83, height: 83 } });
  });

  it('Struct*’s: their origin 28 px in, and no axis past the canvas’s edge however they turn', () => {
    // as the engine places them: in by their bounding sphere and the offset
    const { scale, locationOffsetX, locationOffsetY, radiusScale } = Placed.axes.params;
    const inset = 125 * scale;
    expect([inset + locationOffsetX, inset + locationOffsetY]).toEqual([28, 28]);
    expect(100 * scale * (1 + 0.6 * radiusScale)).toBeLessThan(28);
    expect(helperAtBottom(Placed)).toEqual({ left: { width: 60, height: 60 } });
  });

  it('elsewhere or off, no room; moved, more of it', () => {
    const on = Defaults.axes as { name: 'on'; params: Record<string, unknown> };
    expect(helperAtBottom({ axes: { ...on, params: { ...on.params, location: 'top-left' } } })).toEqual({});
    expect(helperAtBottom({ axes: { name: 'off', params: {} } })).toEqual({});
    const moved = { ...on.params, location: 'bottom-right', locationOffsetX: 10, locationOffsetY: 20 };
    expect(helperAtBottom({ axes: { ...on, params: moved } })).toEqual({ right: { width: 93, height: 103 } });
  });

  it('raised, the axes alone, by their place; at rest, as they were', () => {
    const up = raisedHelper(Defaults, { left: 40, middle: 12, right: 0 });
    expect((up.axes.params as any).locationOffsetY).toBe(40);
    expect(up.scale).toEqual(Defaults.scale);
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
    // from where they are at rest, by the setting's default
    const says = (h: any) => [h.axes.params.locationOffsetY - Rest, h.scale.name];
    return {
      fake,
      /** How far up the axes are drawn and whether the canvas draws the scale, and what the canvas's props say of them. */
      drawn: () => says(drawn.at(-1)!.camera.helper),
      said: () => says(p.engine.canvas3d!.props.camera.helper),
      says,
      inks: () => {
        const h = (q: Canvas3DProps) => {
          const { axes, scale } = q.camera.helper as any;
          return [axes.params.colorZ, axes.params.alpha, scale.params.color, scale.params.labelOutlineColor];
        };
        return { drawn: h(drawn.at(-1)!), said: h(p.engine.canvas3d!.props) };
      },
      raise: async (left: number) => {
        p.plugin.models.canvas.setHelperRaise({ left, middle: 0, right: 0 });
        await p.plugin.settle();
      },
      onPage: async () => {
        const off = p.plugin.models.canvas.showScaleOnPage();
        await p.plugin.settle();
        return async () => {
          off();
          await p.plugin.settle();
        };
      },
    };
  }
  let c: Awaited<ReturnType<typeof attached>>;
  beforeAll(async () => {
    c = await attached();
  });
  afterEach(() => c.raise(0));

  it('draws the axes further up, no setting and none of its props saying so', async () => {
    const saved = JSON.stringify(p.plugin.models.settings.device.value.cameraHelper);
    await c.raise(12);
    expect(c.drawn()).toEqual([12, 'on']);
    expect(c.said()).toEqual([0, 'on']);
    expect(JSON.stringify(p.plugin.models.settings.device.value.cameraHelper)).toBe(saved);
    await c.raise(0);
    expect(c.drawn()).toEqual([0, 'on']);
  });

  it('draws no scale while the page shows one, its props saying it as it was asked for', async () => {
    const first = await c.onPage();
    const second = await c.onPage();
    expect([c.drawn(), c.said()]).toEqual([
      [0, 'off'],
      [0, 'on'],
    ]);
    await c.raise(12);
    expect(c.drawn()).toEqual([12, 'off']);
    // the setting off and on again, on the page
    const on = p.plugin.models.settings.device.value.cameraHelper as { scale: unknown };
    const set = (scale: unknown) =>
      p.plugin.commands.run('settings.set', { area: 'device', values: { cameraHelper: { ...on, scale } } } as never);
    await set({ name: 'off', params: {} });
    expect([c.drawn()[1], c.said()[1]]).toEqual(['off', 'off']);
    await set(on.scale);
    expect([c.drawn()[1], c.said()[1]]).toEqual(['off', 'on']);
    await c.raise(0);
    // the last one gone, the canvas draws its own again
    await first();
    await first();
    expect(c.drawn()).toEqual([0, 'off']);
    await second();
    expect(c.drawn()).toEqual([0, 'on']);
  });

  it('draws its inks to be read on the background shown, none of its props saying so; a color set is kept', async () => {
    const { axes, scale } = Defaults as any;
    const own = [axes.params.colorZ, axes.params.alpha, scale.params.color, scale.params.labelOutlineColor];
    const show = async (color: number | null) => {
      await p.plugin.commands.run('canvas.set-shown-background', { color });
      await p.plugin.settle();
    };
    await show(0xffffff);
    expect(c.inks()).toEqual({ drawn: [own[0], own[1], 0x606060, 0xffffff], said: own });
    await show(0x101820);
    expect(c.inks()).toEqual({ drawn: [0x8aa4ff, 0.8, 0xb0b0b0, 0x101820], said: own });
    expect(inkOn(0x808080).scale.color).toBe(0x000000);
    const now = p.plugin.models.settings.device.value.cameraHelper as any;
    const set = (colorZ: number) => {
      const mine = { ...now, axes: { ...now.axes, params: { ...now.axes.params, colorZ } } };
      return p.plugin.commands.run('settings.set', { area: 'device', values: { cameraHelper: mine } } as never);
    };
    await set(0x123456);
    await p.plugin.settle();
    expect([c.inks().drawn[0], c.inks().said[0]]).toEqual([0x123456, 0x123456]);
    await set(own[0]);
    await show(null);
  });

  it('writes nothing else: a scene that spins by its own (a MolViewSpec scene) spins on', async () => {
    const spin = { name: 'spin' as const, params: { axis: Vec3.create(0, -1, 0), speed: 0.1 } };
    p.engine.setCanvas3DProps({ trackball: { ...p.engine.canvas3d!.props.trackball, animate: spin } });
    await c.raise(40);
    expect(p.engine.canvas3d!.props.trackball.animate).toEqual(spin);
  });

  it('no snapshot holds either; a snapshot, a reset or a frame of an animation keeps what the page asked', async () => {
    const off = await c.onPage();
    await c.raise(40);
    const snapshot = p.engine.state.getSnapshot({ canvas3d: true } as never);
    expect(c.says(snapshot.canvas3d!.props!.camera.helper)).toEqual([0, 'on']);
    await p.engine.state.setSnapshot(snapshot);
    await p.plugin.settle();
    expect(c.drawn()).toEqual([40, 'off']);
    // a frame writes the canvas itself, and says nothing
    p.engine.canvas3d!.setProps(snapshot.canvas3d!.props!);
    expect(c.drawn()).toEqual([40, 'off']);
    p.engine.canvas3d!.setProps((q) => void ((q.camera.helper.axes as any).params.locationOffsetY = Rest + 5));
    expect([c.drawn(), c.said()]).toEqual([
      [45, 'off'],
      [5, 'on'],
    ]);
    // the engine's own reset, which no command of Struct* runs: its default place, the raise and the scale kept
    p.engine.resetCanvas3DProps();
    expect(c.drawn()).toEqual([40 - Rest, 'off']);
    await c.raise(0);
    await off();
    expect(c.drawn()).toEqual([-Rest, 'on']);
    p.engine.canvas3d!.setProps(snapshot.canvas3d!.props!);
  });

  it('an image is the same with something over the canvas and with nothing, its scale too, after a reset too', async () => {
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
    expect((c.fake.props.at(-1) as any).cameraHelper.scale.name).toBe('on');
    const off = await c.onPage();
    await c.raise(12);
    expect(await image()).toBe(bare);
    p.engine.resetCanvas3DProps();
    expect(await image()).toBe(bare);
    expect(c.drawn()).toEqual([12 - Rest, 'off']);
    await off();
  });
});
