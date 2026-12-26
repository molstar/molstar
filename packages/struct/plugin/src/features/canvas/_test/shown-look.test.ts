/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import type { Canvas3DProps } from '@molstar/graphics/canvas3d/canvas3d';
import { Color } from '@molstar/core/util/color';
import type { StructPluginInternals } from '../../../plugin.js';
import { testStructPlugin } from '../../../testing.js';
import type { ManualClock } from '../../../engine/ports.js';
import { Snapshots } from '../../snapshots/index.js';
import { standInCanvasHost } from './stand-in.js';

// A reader's own look over the scene's (plugin › Canvas › The shown look): drawn, never the look's.

let q: StructPluginInternals | undefined;
afterEach(async () => {
  await q?.dispose();
  q = undefined;
});

async function attached() {
  q = (await testStructPlugin({ features: [Snapshots] })) as StructPluginInternals;
  const standIn = standInCanvasHost();
  await q.attachCanvas(standIn.host);
  await q.settle();
  const { canvas } = q.models;
  const show = async (args: object) => {
    const r = await q!.commands.run('canvas.set-shown-look', args);
    await q!.settle();
    return r;
  };
  /** A step, its canvas as it says it: over what the canvas has now, as the MolViewSpec runtime makes it. */
  const step = async (change: (p: Canvas3DProps) => object) => {
    const engine = q!.host.engine;
    const props = canvas.lookProps() ?? engine.canvas3d!.props;
    await engine.state.setSnapshot({ canvas3d: { props: { ...props, ...change(props) } } } as never);
    await q!.settle();
  };
  const look = () => canvas.look().value;
  return { props: () => standIn.props, show, step, look, canvas };
}

describe('the look a reader has over the scene’s', () => {
  it('is drawn, no part of the look, no undo step, and taken back item by item', async () => {
    const { props, show, look, canvas } = await attached();
    const before = canvas.all();
    await show({ background: '#123456', effects: { illumination: true, outline: true } });
    expect(props().renderer.backgroundColor).toBe(0x123456);
    expect(props().illumination.enabled).toBe(true);
    expect(props().postprocessing.outline.name).toBe('on');
    expect(canvas.all()).toEqual(before);
    expect(look().illumination.on).toBe(false);
    expect(q!.models.history.canUndo?.value ?? false).toBe(false);
    await show({ effects: { outline: null } });
    expect(props().postprocessing.outline.name).toBe('off');
    expect(props().illumination.enabled).toBe(true);
    await show({ background: null, effects: null });
    expect(props().renderer.backgroundColor).toBe(look().background.color);
    expect(props().illumination.enabled).toBe(false);
    expect(canvas.shownLook().value).toEqual({});
  });

  it('stays from step to step, and gives each step’s own back, the same as the reader’s or not', async () => {
    const { props, show, step, look } = await attached();
    await show({ background: 0xffffff, effects: { outline: false, illumination: true } });
    const says = (color: number, outline: boolean, illumination: boolean) =>
      step((p) => ({
        renderer: { ...p.renderer, backgroundColor: Color(color) },
        illumination: { ...p.illumination, enabled: illumination },
        postprocessing: {
          ...p.postprocessing,
          outline: outline ? { name: 'on', params: { scale: 2 } } : { name: 'off', params: {} },
        },
      }));
    await says(0x336699, true, false);
    expect(props().renderer.backgroundColor).toBe(0xffffff);
    expect(props().postprocessing.outline.name).toBe('off');
    expect(props().illumination.enabled).toBe(true);
    expect(look()).toMatchObject({ background: { color: 0x336699 }, outline: { on: true, params: { scale: 2 } } });
    expect(look().illumination.on).toBe(false);
    // a step that says just what the reader has: it is the step's too
    await says(0xffffff, false, true);
    expect(look()).toMatchObject({
      background: { color: 0xffffff },
      outline: { on: false },
      illumination: { on: true },
    });
    await says(0x000000, true, false);
    await show({ background: null, effects: null });
    expect(props().renderer.backgroundColor).toBe(0x000000);
    expect(props().postprocessing.outline.name).toBe('on');
    expect(props().illumination.enabled).toBe(false);
  });

  it('is over the page’s color too, and leaves it', async () => {
    const { props, show } = await attached();
    await q!.commands.run('canvas.set-shown-background', { color: 0xeeeeee });
    await show({ background: 0x111111 });
    expect(props().renderer.backgroundColor).toBe(0x111111);
    await q!.commands.run('canvas.set-shown-background', { color: 0xdddddd });
    await q!.settle();
    expect(props().renderer.backgroundColor).toBe(0x111111);
    await show({ background: null });
    expect(props().renderer.backgroundColor).toBe(0xdddddd);
  });

  it('is what an image is made of', async () => {
    const { show } = await attached();
    await show({ effects: { shadow: true } });
    expect(q!.models.canvas.drawnLook().value.shadow.on).toBe(true);
    expect(q!.models.canvas.committedLook().value.shadow.on).toBe(false);
  });

  it('waits with a reader’s illumination while a step moves, and with nothing else', async () => {
    const { props, show, step, look, canvas } = await attached();
    const moving = q!.host.engine.behaviors.state.isAnimating;
    await show({ effects: { illumination: true, outline: true } });
    moving.next(true);
    await q!.settle();
    expect(props().illumination.enabled).toBe(false);
    expect(props().postprocessing.outline.name).toBe('on');
    expect(canvas.illuminationWaits.value).toBe(true);
    // what an image is made of has it still
    expect(canvas.drawnLook().value.illumination.on).toBe(true);
    // a frame of it, its canvas as the step says it
    const frame = { canvas3d: { props: { ...canvas.lookProps() } } };
    await q!.host.engine.state.setAnimationSnapshot({ transition: { frames: [frame] } } as never, 0);
    await q!.settle();
    expect(props().illumination.enabled).toBe(false);
    expect(look().illumination.on).toBe(false);
    moving.next(false);
    await q!.settle();
    expect(props().illumination.enabled).toBe(true);
    expect(look().illumination.on).toBe(false);
    expect(canvas.illuminationWaits.value).toBe(false);
    // a step that spins the scene is no animation, and moves it as much
    await step((p) => ({ trackball: { ...p.trackball, animate: { name: 'spin', params: { speed: 0.1 } } } }));
    expect(props().trackball.animate.name).toBe('spin');
    expect(props().illumination.enabled).toBe(false);
    await step((p) => ({ trackball: { ...p.trackball, animate: { name: 'off', params: {} } } }));
    expect(props().illumination.enabled).toBe(true);
  });

  it('waits while a step of the story plays its animation, on the story’s own clock', async () => {
    const { props, show, canvas } = await attached();
    const { commands, models, host } = q!;
    const clock = host.clock as ManualClock;
    await commands.run('snapshot.add', { title: 'moves' });
    const data = host.engine.state.data.getSnapshot();
    const frames = [1, 2].map(() => ({ durationInMs: 50, data }));
    await commands.run('snapshot.set-transition', { key: 'moves', transition: { frames } });
    await show({ effects: { illumination: true } });
    await commands.run('snapshot.play-transition', { key: 'moves' });
    clock.step(16);
    expect(models.snapshots.transitionPlaying.value).toBe(true);
    expect(canvas.illuminationWaits.value).toBe(true);
    expect(props().illumination.enabled).toBe(false);
    clock.step(200);
    await q!.settle();
    expect(models.snapshots.transitionPlaying.value).toBe(false);
    expect(canvas.illuminationWaits.value).toBe(false);
    expect(props().illumination.enabled).toBe(true);
  });

  it('refuses an effect there is not', async () => {
    const { show } = await attached();
    const r = await show({ effects: { sparkle: true } });
    expect(r.ok).toBe(false);
    expect(!r.ok && r.detail?.code).toBe('struct.canvas.unknown-item');
  });
});
