/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { BehaviorSubject } from 'rxjs';
import { describe, expect, it, vi } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Canvas3DParams } from '@molstar/graphics/canvas3d/canvas3d';
import type { PassSet } from '@molstar/graphics/canvas3d/passes/pass-set';
import type { ScreenEffect } from '@molstar/graphics/canvas3d/effects/effect';
import { PluginCommands } from '@molstar/engine/commands';
import { PluginContext } from '@molstar/engine/context';
import { AnimateStateSnapshotTransition } from '@molstar/engine/state/animation/built-in/state-snapshots';

/** A plugin without WebGL: `canvas3d` and `canvas3dContext` are fakes that record `setProps` calls. */
async function createPlugin() {
  const plugin = new PluginContext({ behaviors: [] });
  await plugin.init();
  const canvas3d = { props: {}, setProps: vi.fn() };
  const canvas3dContext = { props: {}, setProps: vi.fn() };
  (plugin as any).canvas3d = canvas3d;
  (plugin as any).canvas3dContext = canvas3dContext;
  const updated = vi.fn();
  plugin.events.canvas3d.settingsUpdated.subscribe(updated);
  return { plugin, canvas3d, canvas3dContext, updated };
}

describe('canvas props emit settingsUpdated', () => {
  it('setCanvas3DProps sets the props and emits once', async () => {
    const { plugin, canvas3d, updated } = await createPlugin();
    plugin.setCanvas3DProps({ checkeredTransparentBackground: true });
    expect(canvas3d.setProps).toHaveBeenCalledTimes(1);
    expect(updated).toHaveBeenCalledTimes(1);
  });

  it('setCanvas3DContextProps sets the props and emits once', async () => {
    const { plugin, canvas3dContext, updated } = await createPlugin();
    plugin.setCanvas3DContextProps({ transparency: 'blended' });
    expect(canvas3dContext.setProps).toHaveBeenCalledWith({ transparency: 'blended' });
    expect(updated).toHaveBeenCalledTimes(1);
  });

  it("emits once per change of its own, not again for the context's change it made; the context's own changes too", async () => {
    const { plugin, canvas3dContext, updated } = await createPlugin();
    // the context's `changed` (a behavior subject: its first value skipped), emitted by its `setProps`
    const changed = new BehaviorSubject<undefined>(undefined);
    canvas3dContext.setProps.mockImplementation(() => changed.next(undefined));
    (plugin as unknown as { followContextChanges(c: BehaviorSubject<undefined>): void }).followContextChanges(changed);
    expect(updated).toHaveBeenCalledTimes(0);
    plugin.setCanvas3DContextProps({ transparency: 'blended' });
    expect(updated).toHaveBeenCalledTimes(1);
    plugin.setLightMode('hdr');
    expect(updated).toHaveBeenCalledTimes(2);
    // silent: the canvas props set after emit
    plugin.setCanvas3DContextProps({ transparency: 'wboit' }, { silent: true });
    expect(updated).toHaveBeenCalledTimes(2);
    // the context's own change (the screen's range): emitted
    changed.next(undefined);
    expect(updated).toHaveBeenCalledTimes(3);
  });

  it('an extended display range the canvas cannot show is logged once, when asked for', async () => {
    const { plugin, canvas3dContext } = await createPlugin();
    // the fake follows the props, the range in effect standard (as on WebGL)
    const context = canvas3dContext as typeof canvas3dContext & { displayRange: string };
    context.displayRange = 'standard';
    context.props = { displayRange: 'standard' };
    canvas3dContext.setProps.mockImplementation((p: object) => Object.assign(context.props, p));
    const warn = vi.spyOn(plugin.log, 'warn');
    plugin.setCanvas3DContextProps({ displayRange: 'extended' });
    expect(warn).toHaveBeenCalledTimes(1);
    // asked again with the other props (the classic settings pass all of them): not again
    plugin.setCanvas3DContextProps({ transparency: 'blended', displayRange: 'extended' });
    expect(warn).toHaveBeenCalledTimes(1);
    // shown where the canvas can
    plugin.setCanvas3DContextProps({ displayRange: 'standard' });
    context.displayRange = 'extended';
    plugin.setCanvas3DContextProps({ displayRange: 'extended' });
    expect(warn).toHaveBeenCalledTimes(1);
  });

  it('an automatic display range is logged only on an HDR screen the canvas cannot show', async () => {
    const { plugin, canvas3dContext } = await createPlugin();
    const context = canvas3dContext as typeof canvas3dContext & { displayRange: string; hdrScreen: boolean };
    context.displayRange = 'standard';
    context.hdrScreen = false;
    context.props = { displayRange: 'standard' };
    canvas3dContext.setProps.mockImplementation((p: object) => Object.assign(context.props, p));
    const warn = vi.spyOn(plugin.log, 'warn');
    // a standard screen: automatic is standard, as it should be
    plugin.setCanvas3DContextProps({ displayRange: 'auto' });
    expect(warn).not.toHaveBeenCalled();
    // an HDR screen the canvas can't show: said
    context.hdrScreen = true;
    plugin.setCanvas3DContextProps({ displayRange: 'standard' });
    plugin.setCanvas3DContextProps({ displayRange: 'auto' });
    expect(warn).toHaveBeenCalledTimes(1);
  });

  it('a light mode sets the canvas props and the context display range, emitting once', async () => {
    const { plugin, canvas3d, canvas3dContext, updated } = await createPlugin();
    const canvas = canvas3d as typeof canvas3d & { props: object };
    canvas.props = PD.getDefaultValues(Canvas3DParams);
    canvas3d.setProps.mockImplementation((p: Record<string, object>) => {
      const c = canvas.props as Record<string, object>;
      for (const k of Object.keys(p)) c[k] = { ...c[k], ...p[k] };
    });
    const context = canvas3dContext as typeof canvas3dContext & { displayRange: string; hdrScreen: boolean };
    context.displayRange = 'standard';
    context.hdrScreen = false;
    context.props = { displayRange: 'standard' };
    canvas3dContext.setProps.mockImplementation((p: object) => Object.assign(context.props, p));
    expect(plugin.lightMode).toBe('classic');
    plugin.setLightMode('hdr');
    expect(canvas3d.setProps).toHaveBeenCalledTimes(1);
    expect(canvas3dContext.setProps).toHaveBeenCalledWith({ displayRange: 'auto' });
    expect(updated).toHaveBeenCalledTimes(1);
    expect(plugin.lightMode).toBe('hdr');
    // custom: nothing set
    plugin.setLightMode('custom');
    expect(canvas3d.setProps).toHaveBeenCalledTimes(1);
  });

  it('neither emits without a canvas', async () => {
    const plugin = new PluginContext({ behaviors: [] });
    await plugin.init();
    const updated = vi.fn();
    plugin.events.canvas3d.settingsUpdated.subscribe(updated);
    plugin.setCanvas3DProps({});
    plugin.setCanvas3DContextProps({});
    expect(updated).not.toHaveBeenCalled();
  });

  it('clear(true) resets the viewport settings and emits once', async () => {
    const { plugin, canvas3d, updated } = await createPlugin();
    await plugin.clear(true);
    expect(canvas3d.setProps).toHaveBeenCalledTimes(1);
    expect(updated).toHaveBeenCalledTimes(1);
  });

  it("ResetSettings resets the listed effects not built in and the context's display range, emitting once", async () => {
    const { plugin, canvas3d, canvas3dContext, updated } = await createPlugin();
    const glow = {
      id: 'glow',
      param: PD.MappedStatic('off', { on: PD.Group({ strength: PD.Numeric(1) }), off: PD.Group({}) }),
      stage: 'look',
      order: 0,
      reads: [],
      programs: [],
      isEnabled: (p: { name: string }) => p.name === 'on',
      create: () => ({}),
    } as unknown as ScreenEffect;
    plugin.canvas3dEffects.add(glow);
    try {
      updated.mockClear();
      await PluginCommands.Canvas3D.ResetSettings(plugin, {});
      expect(canvas3d.setProps).toHaveBeenCalledTimes(1);
      const set = canvas3d.setProps.mock.calls[0][0] as { postprocessing: Record<string, unknown> };
      expect(set.postprocessing.glow).toEqual({ name: 'off', params: {} });
      expect(canvas3dContext.setProps).toHaveBeenCalledWith({ displayRange: 'standard' });
      expect(updated).toHaveBeenCalledTimes(1);
    } finally {
      plugin.canvas3dEffects.remove(glow);
    }
  });

  it('clear() leaves the canvas alone', async () => {
    const { plugin, canvas3d, updated } = await createPlugin();
    await plugin.clear();
    expect(canvas3d.setProps).not.toHaveBeenCalled();
    expect(updated).not.toHaveBeenCalled();
  });

  it('the SetSettings command emits once', async () => {
    const { plugin, canvas3d, updated } = await createPlugin();
    await PluginCommands.Canvas3D.SetSettings(plugin, { settings: { checkeredTransparentBackground: true } });
    expect(canvas3d.setProps).toHaveBeenCalledTimes(1);
    expect(updated).toHaveBeenCalledTimes(1);
  });

  it('snapshot restore of canvas3d and canvas3dContext props emits', async () => {
    const { plugin, canvas3d, canvas3dContext, updated } = await createPlugin();
    await plugin.state.setSnapshot({
      id: 'test',
      canvas3d: { props: {} as any },
      canvas3dContext: { props: {} as any },
    } as any);
    expect(canvas3d.setProps).toHaveBeenCalledTimes(1);
    expect(canvas3dContext.setProps).toHaveBeenCalledTimes(1);
    // one emit for the SetSettings command, one for the context props
    expect(updated).toHaveBeenCalledTimes(2);
  });

  it("a snapshot holds no stats display, nor sets it: the device's, not the scene's", async () => {
    const { plugin, canvas3d } = await createPlugin();
    const on = { name: 'on', params: { interval: 500 } };
    (canvas3d as { props: object }).props = { ...PD.getDefaultValues(Canvas3DParams), stats: on };
    const snapshot = plugin.state.getSnapshot({ camera: false, canvas3d: true });
    expect(snapshot.canvas3d?.props).toBeDefined();
    expect('stats' in snapshot.canvas3d!.props!).toBe(false);
    // one made before (with it), and one without (normalized: the default's off)
    for (const props of [{ stats: on }, {}]) {
      canvas3d.setProps.mockClear();
      await plugin.state.setSnapshot({ id: 'test', canvas3d: { props } } as any);
      expect(canvas3d.setProps).toHaveBeenCalledTimes(1);
      expect(canvas3d.setProps.mock.calls[0][0].stats).toBeUndefined();
    }
  });

  it('scrubbed transition frames with canvas3d props emit once they settle', async () => {
    const { plugin, canvas3d, updated } = await createPlugin();
    vi.useFakeTimers();
    try {
      const snapshot = { id: 'test', transition: { frames: [{ canvas3d: { props: {} } }] } } as any;
      await plugin.state.setAnimationSnapshot(snapshot, 0);
      await plugin.state.setAnimationSnapshot(snapshot, 0);
      expect(canvas3d.setProps).toHaveBeenCalledTimes(2);
      expect(updated).not.toHaveBeenCalled();
      vi.runAllTimers();
      expect(updated).toHaveBeenCalledTimes(1);
    } finally {
      vi.useRealTimers();
    }
  });

  it('a playing transition sets the frames silently and emits once on teardown', async () => {
    const { plugin, canvas3d, updated } = await createPlugin();
    const frame = { durationInMs: 10, canvas3d: { props: {} } };
    const snapshot = { id: 'test', canvas3d: { props: {} }, transition: { frames: [frame, frame, frame] } } as any;
    const state = { totalDuration: 30, snapshots: [{ snapshot }], currentIndex: 0, isInitial: true };
    const ctx = { params: {}, plugin };
    for (const current of [5, 15]) {
      await AnimateStateSnapshotTransition.apply(state, { lastApplied: 0, current }, ctx);
    }
    expect(canvas3d.setProps).toHaveBeenCalledTimes(2);
    expect(updated).not.toHaveBeenCalled();
    await AnimateStateSnapshotTransition.teardown!({}, state, plugin);
    expect(updated).toHaveBeenCalledTimes(1);
    // nothing new to say
    await AnimateStateSnapshotTransition.teardown!({}, state, plugin);
    expect(updated).toHaveBeenCalledTimes(1);
  });

  it('a pass composed or not emits: its settings shown or hidden', async () => {
    const { plugin, updated } = await createPlugin();
    const volume = { programs: [] } as unknown as PassSet['volume'];
    plugin.canvas3dPasses.add({ volume });
    expect(updated).toHaveBeenCalledTimes(1);
    plugin.canvas3dPasses.remove({ volume });
    expect(updated).toHaveBeenCalledTimes(2);
  });
});
