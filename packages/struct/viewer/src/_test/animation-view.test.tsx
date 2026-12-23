/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Animation panel (viewer › Animation): a rail tab; Play (the animation, its params, Play and Stop) and Wiggle
// (mode, amplitude, Apply and Clear), every action a command.

import { flush } from '@molstar/ui/dom';
import { viewOpen } from '@molstar/ui/shell/layout';
import type { StructPlugin } from '@molstar/struct-plugin';
import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import type { StructViewer } from '../viewer.js';
import { AnimationModel } from '../views/animation/animation-model.js';
import { loadAnimationPanel } from '../views/animation/animation-tab.js';
import { loadStateTreePage } from '../views/state-tree/state-tree-view.js';
import { defaultPlugin, load1cbs, microtasks, mountViewer } from './fixture.js';

let plugin: StructPlugin;
let el: HTMLElement;
let viewer: StructViewer;
let close: () => Promise<void>;
let ran: { id: string; args: Record<string, unknown> }[] = [];
let stop: () => void;
beforeAll(async () => {
  plugin = await defaultPlugin();
  await load1cbs(plugin);
  ({ el, close, viewer } = await mountViewer(plugin));
  const sub = plugin.events.command.subscribe((e) => ran.push({ id: e.id, args: e.args as Record<string, unknown> }));
  stop = () => sub.unsubscribe();
});
afterAll(async () => {
  stop();
  await close();
  await plugin.dispose();
});

const animate = () => (plugin.models.settings.device.value.animate as { name?: string } | undefined)?.name ?? 'off';

describe('the Animation panel (viewer › Animation)', () => {
  it('a rail tab: Play (the animation, its params) and Wiggle, each with its actions', async () => {
    await loadAnimationPanel();
    expect((await plugin.commands.run('view.open', { view: 'animation' })).ok).toBe(true);
    await microtasks();
    await loadAnimationPanel();
    flush();
    expect(el.querySelector('nav button[aria-label="Animation"]')).not.toBeNull();
    expect(viewOpen(viewer.shell.layout.value, 'core.tab.animation')).toBe(true);
    const view = el.querySelector<HTMLElement>('[data-msui-view="core.tab.animation"]')!;
    expect(view.querySelector('[data-animation-part="play"]')!.textContent).toContain('Animation');
    expect(view.querySelector('[data-animation-part="wiggle"]')!.textContent).toContain('Mode');
    const names = [...view.querySelectorAll('button')].map((b) => b.textContent?.trim());
    for (const n of ['Play', 'Stop', 'Apply', 'Clear']) expect(names).toContain(n);
  });

  it('every animation this plugin plays is a choice: the camera spin and rock (their v5 params), the frames, the snapshots, the state animations', () => {
    const m = new AnimationModel(plugin);
    expect(m.choices.map((c) => c.id)).toEqual([
      'spin',
      'rock',
      'frames',
      'snapshots',
      'unwind',
      'structure-spin',
      'explode',
      'interpolate',
    ]);
    // v5's: the duration and loop (unwind, spin), the structure, the axis and origin
    expect(Object.keys(m.choice('unwind').form.params)).toEqual(['durationMs', 'loop', 'structure']);
    expect(Object.keys(m.choice('structure-spin').form.params)).toEqual([
      'durationMs',
      'loop',
      'axis',
      'axisVector',
      'origin',
      'originVector',
    ]);
    expect(Object.keys(m.choice('explode').form.params)).toEqual(['durationMs']);
    expect(Object.keys(m.choice('spin').form.params)).toEqual(['speed', 'axis']);
    expect(Object.keys(m.choice('rock').form.params)).toContain('angle');
    expect(Object.keys(m.choice('frames').form.params)).toEqual([
      'mode',
      'direction',
      'timing',
      'secondsPerPass',
      'targetFps',
      'maxFps',
    ]);
  });

  it("the frames' form is v5's trajectory options: the direction, the timing and its rate, passed to set-options", async () => {
    const m = new AnimationModel(plugin);
    m.picked.set('frames');
    const form = m.choice('frames').form;
    const params = form.params as Record<string, { hideIf?: (v: object) => boolean }>;
    const shown = () => Object.keys(params).filter((k) => !params[k].hideIf?.(form.values.value as object));
    expect(shown()).toEqual(['mode', 'direction', 'timing', 'secondsPerPass']);
    form.set('timing' as never, 'computed' as never);
    form.set('direction' as never, 'backward' as never);
    expect(shown()).toEqual(['mode', 'direction', 'timing', 'targetFps']);
    ran = [];
    await m.play();
    expect(ran.find((r) => r.id === 'trajectory.set-options')?.args).toMatchObject({
      direction: 'backward',
      timing: 'computed',
      targetFps: 30,
    });
    expect(plugin.models.trajectory.value).toMatchObject({ direction: 'backward', timing: 'computed' });
    await plugin.commands.run('trajectory.set-options', { direction: 'forward', timing: 'fixed' });
  });

  it('Play runs the trackball as the device setting, Stop turns it off; one plays at a time', async () => {
    const m = new AnimationModel(plugin);
    m.picked.set('rock');
    await m.play();
    expect(animate()).toBe('rock');
    expect(m.playing.value).toBe('rock');
    m.picked.set('spin');
    await m.play();
    expect(animate()).toBe('spin');
    await m.stop();
    expect(animate()).toBe('off');
    expect(m.playing.value).toBeUndefined();
  });

  it('Stop stops everything that plays: the camera spinning and the story played elsewhere alike', async () => {
    const m = new AnimationModel(plugin);
    await plugin.commands.run('snapshot.add', { title: 'One' });
    await plugin.commands.run('snapshot.add', { title: 'Two' });
    await plugin.commands.run('camera.spin', { on: true });
    await plugin.commands.run('snapshot.play', {});
    expect([m.playing.value, plugin.models.snapshots.playing.value]).toEqual(['spin', true]);
    await m.stop();
    expect(animate()).toBe('off');
    expect(plugin.models.snapshots.playing.value).toBe(false);
    expect(m.playing.value).toBeUndefined();
    await plugin.commands.run('snapshot.clear', { confirm: true });
  });

  it('Play runs the state animations through animation.play with their params; Stop stops them; one plays at a time', async () => {
    const m = new AnimationModel(plugin);
    ran = [];
    m.picked.set('structure-spin');
    m.choice('structure-spin').form.set('axis', 'b' as never);
    m.choice('structure-spin').form.set('loop', false as never);
    m.choice('structure-spin').form.set('durationMs', 1500 as never);
    await m.play();
    expect(ran.find((r) => r.id === 'animation.play')!.args).toEqual({
      animation: 'spin',
      durationMs: 1500,
      loop: false,
      axis: 'b',
    });
    expect(m.playing.value).toBe('structure-spin');
    // another one stops it first; the camera's spin too
    m.picked.set('unwind');
    await m.play();
    expect(m.allPlaying.value).toEqual(['unwind']);
    m.picked.set('rock');
    await m.play();
    expect(m.allPlaying.value).toEqual(['rock']);
    await m.stop();
    ran = [];
    m.picked.set('explode');
    await m.play();
    expect(m.playing.value).toBe('explode');
    await m.stop();
    expect(m.playing.value).toBeUndefined();
    expect(ran.map((r) => r.id)).toEqual(['animation.play', 'animation.stop']);
  });

  it('Stop while Play is starting wins: nothing plays after it, whatever the start was at', async () => {
    const m = new AnimationModel(plugin);
    // from nothing: the start's one command in flight
    for (const id of ['spin', 'structure-spin'] as const) {
      m.picked.set(id);
      const start = m.play();
      const stopped = m.stop();
      expect(m.busy.value).toBe(true);
      await Promise.all([start, stopped]);
      expect(m.allPlaying.value, id).toEqual([]);
    }
    // from another: Stop while Play stops that one; the one picked never starts
    m.picked.set('spin');
    await m.play();
    ran = [];
    m.picked.set('structure-spin');
    await Promise.all([m.play(), m.stop()]);
    expect(m.allPlaying.value).toEqual([]);
    expect(ran.map((r) => r.id)).not.toContain('animation.play');
    expect(m.busy.value).toBe(false);
    // the next Play plays
    await m.play();
    expect(m.allPlaying.value).toEqual(['structure-spin']);
    await m.stop();
  });

  it('Stop between the frames’ options and their play: they do not play', async () => {
    // the frames as a plugin with a trajectory runs them: each command answered when the test says
    const calls: { id: string; done: () => void }[] = [];
    const run = vi
      .spyOn(plugin.commands, 'run')
      .mockImplementation(
        ((id: string) =>
          new Promise((r) => calls.push({ id, done: () => r({ ok: true, result: {} } as never) }))) as never,
      );
    try {
      const m = new AnimationModel(plugin);
      m.picked.set('frames');
      const start = m.play();
      const stopped = m.stop();
      await microtasks();
      expect(calls.map((c) => c.id)).toEqual(['trajectory.set-options']);
      calls[0].done();
      await microtasks();
      expect(calls.map((c) => c.id)).toEqual(['trajectory.set-options']);
      await Promise.all([start, stopped]);
      expect(calls.map((c) => c.id)).toEqual(['trajectory.set-options']);
    } finally {
      run.mockRestore();
    }
  });

  it('Wiggle: Apply runs representation.wiggle with the mode (and the amplitude for Uncertainty); Clear clears', async () => {
    const m = new AnimationModel(plugin);
    ran = [];
    m.wiggle.set('mode', 'uncertainty' as never);
    m.wiggle.set('amplitude', 0.5 as never);
    await m.applyWiggle();
    await m.clearWiggle();
    const wiggles = ran.filter((r) => r.id === 'representation.wiggle').map((r) => r.args);
    expect(wiggles).toEqual([{ mode: 'uncertainty', scale: 0.5 }, { mode: 'clear' }]);
  });

  it('view.state-tree still opens the state tree, now a docked panel', async () => {
    await loadStateTreePage();
    expect((await plugin.commands.run('view.state-tree', {})).ok).toBe(true);
    await plugin.settle();
    await microtasks();
    expect(viewOpen(viewer.shell.layout.value, 'core.tab.state-tree')).toBe(true);
  });
});
