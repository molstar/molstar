/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Animation's model (viewer › Animation): the animation, its params, Play and Stop, every action a command.

import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { StructPlugin } from '@molstar/struct-plugin';
import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import type { StructViewer } from '../viewer.js';
import { AnimationModel } from '../views/animation/animation-model.js';
import { defaultPlugin, load1cbs, microtasks, mountViewer } from './fixture.js';

let plugin: StructPlugin;
let viewer: StructViewer;
let close: () => Promise<void>;
let ran: { id: string; args: Record<string, unknown> }[] = [];
let stop: () => void;
beforeAll(async () => {
  plugin = await defaultPlugin();
  await load1cbs(plugin);
  ({ close, viewer } = await mountViewer(plugin));
  const sub = plugin.events.command.subscribe((e) => ran.push({ id: e.id, args: e.args as Record<string, unknown> }));
  stop = () => sub.unsubscribe();
});
afterAll(async () => {
  stop();
  await close();
  await plugin.dispose();
});

const animate = () => (plugin.models.settings.device.value.animate as { name?: string } | undefined)?.name ?? 'off';

describe('Animation (viewer › Animation)', () => {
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
      'wiggle',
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
    // the next Play plays
    await m.play();
    expect(m.allPlaying.value).toEqual(['structure-spin']);
    await m.stop();
  });

  it('Stop between the frames’ options and their play: they do not play', async () => {
    // the viewer started (its layout's first write done): what runs from here is the panel's
    await viewer.settle();
    // the frames as a plugin with a trajectory runs them: each of theirs answered when the test says, the rest run
    const calls: { id: string; done: () => void }[] = [];
    const real = plugin.commands.run.bind(plugin.commands) as (...args: unknown[]) => Promise<unknown>;
    const run = vi
      .spyOn(plugin.commands, 'run')
      .mockImplementation(((id: string, ...rest: unknown[]) =>
        id.startsWith('trajectory.')
          ? new Promise((r) => calls.push({ id, done: () => r({ ok: true, result: {} } as never) }))
          : real(id, ...rest)) as never);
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

  it('Unwind lists the structures there are now, what was set in it kept', async () => {
    const m = new AnimationModel(plugin);
    m.picked.set('unwind');
    const options = () =>
      (m.shown.value.form.params as unknown as { structure: { options: [string, string][] } }).structure.options;
    const [ref] = plugin.models.scene.current.value;
    expect(options().map(([v]) => v)).toEqual(['', ref]);
    m.shown.value.form.set('durationMs', 1200 as never);
    m.shown.value.form.set('structure', ref as never);
    await load1cbs(plugin);
    expect(options()).toHaveLength(3);
    expect(m.shown.value.form.values.value).toMatchObject({ durationMs: 1200, structure: ref });
    await plugin.commands.run('structure.remove', { structure: plugin.models.scene.current.value.at(-1)! } as never);
  });

  it('Wiggle: v5’s modes and amplitude, over everything or a part; what plays goes on, and Stop ends it all', async () => {
    const m = new AnimationModel(plugin);
    m.picked.set('wiggle');
    const { mode, scale, target } = m.shown.value.form.params as unknown as {
      mode: PD.Select<string>;
      scale: PD.Numeric;
      target: PD.Select<string>;
    };
    expect(mode.options.map(([v]) => v)).toEqual(['dynamics', 'uncertainty']);
    expect([scale.label, scale.defaultValue, scale.min, scale.max]).toEqual(['Amplitude', 1, 0, 1]);
    expect([scale.hideIf?.({ mode: 'dynamics' }), scale.hideIf?.({ mode: 'uncertainty' })]).toEqual([true, false]);
    const [ref] = plugin.models.scene.current.value;
    expect(target.options.slice(0, 2).map(([v]) => v)).toEqual(['', `@${ref}`]);
    const part = target.options[2][0];
    await plugin.commands.run('camera.spin', { on: true });
    for (const of of ['', part]) {
      m.shown.value.form.set('target', of as never);
      expect(await m.play()).toMatchObject({ ok: true });
      expect(m.allPlaying.value).toEqual(['spin', 'wiggle']);
    }
    // one that only looks at the scene leaves the scene's wiggle be
    m.picked.set('rock');
    await m.play();
    expect(m.allPlaying.value).toEqual(['rock', 'wiggle']);
    // hidden, so not a current structure: Stop reaches it
    await plugin.commands.run('scene.set-visibility', { node: ref, visible: false } as never);
    await m.stop();
    expect(m.allPlaying.value).toEqual([]);
    // an undo of the Stop wiggles again, and says so
    await plugin.commands.run('history.undo' as never);
    expect(m.allPlaying.value).toEqual(['wiggle']);
    await m.stop();
    expect(m.allPlaying.value).toEqual([]);
    await plugin.commands.run('scene.set-visibility', { node: ref, visible: true } as never);
  });

  it('Wiggle of everything is every structure, whichever is current; its parts are the scene’s as they come', async () => {
    const m = new AnimationModel(plugin);
    m.picked.set('wiggle');
    const [a] = plugin.models.scene.current.value;
    await load1cbs(plugin);
    const run = (id: string, args: object) => plugin.commands.run(id as never, args as never);
    const b = plugin.models.scene.roots.value.at(-1)!.id;
    const options = () => (m.shown.value.form.params as unknown as { target: PD.Select<string> }).target.options;
    const off = m.shown.listen(() => {});
    const before = options().length;
    expect(await run('component.add', { target: 'A:10-20', structures: [b] })).toMatchObject({ ok: true });
    await plugin.settle();
    expect(options().length).toBeGreaterThan(before);
    off();
    await run('selection.set', { target: { structures: [a], select: { address: 'A:10-20' } } });
    expect(plugin.models.scene.current.value).toEqual([a]);
    const moving = () =>
      [...plugin.host.engine.state.data.cells.values()]
        .filter((c) => c.transform.transformer.id === 'ms-plugin.structure-representation-3d')
        .map((c) => (c.transform.params as any).type.params.animation.wiggleAmplitude > 0);
    expect(await m.play()).toMatchObject({ ok: true });
    expect(moving().length).toBeGreaterThan(3);
    expect(moving().every((x) => x)).toBe(true);
    await m.stop();
    expect(moving().some((x) => x)).toBe(false);
    await run('selection.clear', {});
    await run('structure.remove', { structure: b });
    m.dispose();
  });

  it('Stop ends a representation’s own wiggle; with no structure left nothing plays', async () => {
    const m = new AnimationModel(plugin);
    m.picked.set('wiggle');
    const run = (id: string, args: object) => plugin.commands.run(id as never, args as never);
    const repr = [...plugin.host.engine.state.data.cells.values()].find(
      (c) => c.transform.transformer.id === 'ms-plugin.structure-representation-3d',
    )!.transform.ref;
    expect(
      await run('representation.update', { ref: repr, path: 'type.params.animation.wiggleAmplitude', value: 0.6 }),
    ).toMatchObject({ ok: true });
    expect(m.allPlaying.value).toEqual(['wiggle']);
    expect(await m.stop()).toMatchObject({ ok: true });
    expect(m.allPlaying.value).toEqual([]);
    // (an uncertainty of no amplitude moves nothing)
    m.shown.value.form.set('mode', 'uncertainty' as never);
    m.shown.value.form.set('scale', 0 as never);
    await m.play();
    expect(m.allPlaying.value).toEqual([]);
    m.shown.value.form.set('mode', 'dynamics' as never);
    await m.play();
    expect(m.allPlaying.value).toEqual(['wiggle']);
    for (const s of plugin.models.scene.roots.value)
      expect(await run('structure.remove', { structure: s.id })).toMatchObject({ ok: true });
    expect(m.allPlaying.value).toEqual([]);
    await load1cbs(plugin);
    await m.stop();
    expect(m.allPlaying.value).toEqual([]);
    m.dispose();
  });

  it('Play wiggles what a preset or a load made since; Stop leaves a representation’s other settings', async () => {
    const m = new AnimationModel(plugin);
    m.picked.set('wiggle');
    const run = (id: string, args: object) => plugin.commands.run(id as never, args as never);
    const drawn = () =>
      [...plugin.host.engine.state.data.cells.values()]
        .filter((c) => c.transform.transformer.id === 'ms-plugin.structure-representation-3d')
        .map((c) => ({ ref: c.transform.ref, animation: (c.transform.params as any).type.params.animation }));
    const moving = () => drawn().map((d) => d.animation.wiggleAmplitude > 0);
    const playsAll = async () => {
      expect(await m.play()).toMatchObject({ ok: true });
      expect(moving().length).toBeGreaterThan(0);
      expect(moving()).not.toContain(false);
      expect(m.allPlaying.value).toEqual(['wiggle']);
    };
    await playsAll();
    expect(await run('structure.apply-preset.polymer-cartoon', {})).toMatchObject({ ok: true });
    await playsAll();
    await load1cbs(plugin);
    await playsAll();
    for (const s of plugin.models.scene.roots.value)
      expect(await run('structure.remove', { structure: s.id })).toMatchObject({ ok: true });
    await load1cbs(plugin);
    await playsAll();
    const { ref } = drawn()[0];
    expect(
      await run('representation.update', { ref, path: 'type.params.animation.tumbleSpeed', value: 5 }),
    ).toMatchObject({ ok: true });
    const speed = () => drawn().find((d) => d.ref === ref)!.animation.tumbleSpeed;
    await m.stop();
    expect(moving()).not.toContain(true);
    expect(speed()).toBe(5);
    await playsAll();
    await m.stop();
    expect([moving().includes(true), speed()]).toEqual([false, 5]);
    m.dispose();
  });

  it('Wiggle is no style: the command menu’s Styles leaves it to Animation', () => {
    expect(plugin.commands.get('representation.wiggle' as never)).not.toHaveProperty('group');
  });
});
