/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Canvas3DContext } from '@molstar/graphics/canvas3d/canvas3d';
import { memoryStorage, type StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { testStructPlugin } from '@molstar/struct-plugin/testing';
import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import { DeviceParams } from '@molstar/struct-plugin/features/canvas/device';
import { StatusModel } from '@molstar/ui/status/status-model';
import { DefaultStructViewerSpec } from '../spec.js';
import { followMessageSeconds, MessageSeconds, messageSeconds } from '../status.js';
import { State } from '@molstar/core/reactive';
import { DeviceSettingsGroups, type KeptItem, SettingsViewModel } from '../views/settings/settings-model.js';
import { defaultPlugin } from './fixture.js';

// The Settings view's model in Node (viewer › Settings): the grouped forms through `settings.set`, the behaviors
// through the generic `behavior.*` commands, the Storage view through `storage.*`, and v5's settings run where they are.

let plugin: StructPlugin;
let m: SettingsViewModel;
beforeAll(async () => {
  plugin = await defaultPlugin();
  m = new SettingsViewModel(plugin, { behaviorsFirst: DefaultStructViewerSpec().settings?.behaviorsFirst ?? [] });
});
afterAll(async () => {
  m.dispose();
  await plugin.dispose();
});

const settle = () => plugin.settle();
const group = (id: string) => m.groups.find((g) => g.id === id)!;
const device = () => plugin.models.settings.device.value as Record<string, unknown>;

describe('the grouped forms (viewer › Settings)', () => {
  it('Appearance (the layout area), Camera controls, Performance, Advanced (the device’s); an edit is `settings.set`', async () => {
    expect(m.groups.map((g) => g.title)).toEqual(['Appearance', 'Camera controls', 'Performance', 'Advanced']);
    group('appearance').form.set('theme', 'dark');
    group('performance').form.set('pixelScale', 0.5);
    await settle();
    expect(plugin.models.settings.group('layout').value.theme).toBe('dark');
    expect(device().pixelScale).toBe(0.5);
    // a change from elsewhere (a host, Forget) shows in the form
    await plugin.commands.run('settings.set', { area: 'device', values: { pixelScale: 0.75 } });
    expect(group('performance').form.values.value.pixelScale).toBe(0.75);
  });

  it("Appearance › Messages: a message's seconds (5 by default, 2 to 15), kept in layout, followed by the status line", async () => {
    const status = new StatusModel();
    const stop = followMessageSeconds(plugin, status);
    expect(group('appearance').form.values.value.messageSeconds).toBe(MessageSeconds.default);
    expect(status.fadeMs).toBe(3000);
    group('appearance').form.set('messageSeconds', 8);
    await settle();
    expect(plugin.models.settings.group('layout').value.messageSeconds).toBe(8);
    expect(status.fadeMs).toBe(8000);
    // a kept value out of range (a host's, an older store's) is clamped
    expect(messageSeconds({ messageSeconds: 60 })).toBe(MessageSeconds.max);
    expect(messageSeconds({ messageSeconds: 'x' })).toBe(MessageSeconds.default);
    stop();
    await plugin.commands.run('settings.set', { area: 'layout', values: { messageSeconds: MessageSeconds.default } });
  });

  it('a row held by its press: one transaction on its setting (the canvas card’s same row the same key), the later write shown once released', async () => {
    const perf = group('performance').form;
    perf.begin('pixelScale');
    perf.setAt('pixelScale', 0.6);
    // the setting's transaction: every view of this setting edits one key
    expect(plugin.commands.transactions.has('setting:device/pixelScale')).toBe(true);
    await plugin.commands.run('settings.set', { area: 'device', values: { pixelScale: 0.9 } });
    expect(perf.values.value.pixelScale).toBe(0.6);
    perf.commit('pixelScale');
    await plugin.commands.transactions.idle();
    await settle();
    // the later write is the setting's (it came after the drag's send): the row shows it once released
    expect(device().pixelScale).toBe(0.9);
    expect(perf.values.value.pixelScale).toBe(0.9);
    expect(plugin.commands.transactions.has('setting:device/pixelScale')).toBe(false);
  });

  it('the search: a group shows when its title or a row takes the words; "perf pixel" finds Performance › Pixel scale', () => {
    const perf = m.groupSearch(group('performance'));
    m.query.set('perf pixel');
    expect(perf.value?.any).toBe(true);
    expect(perf.value?.rows.get('/pixelScale')).toBe(true);
    expect(m.groupSearch(group('appearance')).value?.any).toBe(false);
    m.query.set('');
    expect(perf.value).toBeUndefined();
  });
});

/** v5's settings (FullSettings: the canvas context's params, the device's canvas items, the behavior tree) → here. */
const V5Settings: Record<string, readonly [group: string, key: string, value: unknown]> = {
  'Canvas3DContext.resolutionMode': ['performance', 'resolutionMode', 'native'],
  'Canvas3DContext.pixelScale': ['performance', 'pixelScale', 1.5],
  'Canvas3DContext.pickScale': ['performance', 'pickScale', 0.5],
  'Canvas3DContext.transparency': ['performance', 'transparency', 'blended'],
  'Canvas3DContext.displayRange': ['advanced', 'displayRange', 'extended'],
  'Canvas3DParams.multiSample': [
    'performance',
    'multiSample',
    { mode: 'on', sampleLevel: 2, reduceFlicker: true, reuseOcclusion: true },
  ],
  'Canvas3DParams.hiZ': ['performance', 'hiZ', { enabled: true, maxFrameLag: 10, minLevel: 3 }],
  'Canvas3DParams.trackball.animate': ['camera', 'animate', { name: 'spin', params: { speed: 1 } }],
  'Canvas3DParams.trackball.rotateSpeed': ['camera', 'rotateSpeed', 3],
  'Canvas3DParams.trackball.zoomSpeed': ['camera', 'zoomSpeed', 9],
  'Canvas3DParams.renderer (backend)': ['advanced', 'backend', 'webgl2'],
  'Canvas3DParams.postprocessing.antialiasing': ['performance', 'postprocessing', { enabled: false }],
  'Canvas3DParams.dpoitIterations': ['performance', 'dpoitIterations', 4],
  'Canvas3DParams.cameraResetDurationMs': ['camera', 'cameraReset', { durationMs: 500 }],
  'Canvas3DParams.trackball.panSpeed': ['camera', 'trackball', { panSpeed: 2 }],
  'Canvas3DParams.checkeredTransparentBackground': ['advanced', 'checkeredTransparentBackground', false],
  'Canvas3DParams.renderer.pickingAlphaThreshold': ['advanced', 'pickingAlphaThreshold', 0.2],
  'Canvas3DParams.camera.stereo (eyes)': ['advanced', 'stereoCamera', { eyeSeparation: 0.05 }],
};

describe("v5's settings → the Settings view's groups (each run)", () => {
  it('every v5 canvas context param has a row', () => {
    const rows = Object.keys(V5Settings).filter((k) => k.startsWith('Canvas3DContext.'));
    expect(rows.map((k) => k.slice('Canvas3DContext.'.length)).sort()).toEqual(
      Object.keys(Canvas3DContext.Params).sort(),
    );
  });
  for (const [v5, [g, key, value]] of Object.entries(V5Settings))
    it(`v5 ${v5} → ${g} › ${key}`, async () => {
      expect(DeviceSettingsGroups.find(([id]) => id === g)?.[2]).toContain(key);
      const form = group(g).form;
      const v = typeof value === 'object' ? { ...(form.values.value[key] as object), ...(value as object) } : value;
      form.set(key, v as never);
      await settle();
      if (typeof v === 'object') expect(device()[key]).toMatchObject(v as object);
      else expect(device()[key]).toBe(v);
    });

  it("v5's behavior tree → Behaviors: each behavior a switch, its options, Reset", () => {
    const ids = m.behaviors.value.flatMap((g) => g.rows.value.map((r) => r.id));
    expect(ids).toEqual(expect.arrayContaining(plugin.models.behaviors.value.map((b) => b.id)));
  });
});

describe('the device’s groups', () => {
  it('every `DeviceParams` key is in one of the groups', () => {
    const grouped = DeviceSettingsGroups.flatMap(([, , keys]) => keys);
    for (const k of Object.keys(DeviceParams)) expect(grouped, k).toContain(k);
  });
});

describe('Behaviors (the generic commands)', () => {
  it('every behavior, grouped by category, the focus’s surroundings first; what each runs on', () => {
    const groups = m.behaviors.value;
    expect(groups[0].rows.value[0].id).toBe('focus.behavior.surroundings');
    // one group a category, whatever its case
    expect(groups.filter((g) => g.id === 'focus')).toHaveLength(1);
    expect(
      groups.find((g) => g.id === 'camera')!.rows.value.find((r) => r.id === 'camera.behavior.frame-on-load')!.runsOn,
    ).toBe('a load');
  });

  it('a switch is on while its behavior is enabled, registered or not yet (a fresh plugin’s surroundings)', async () => {
    const fresh = await defaultPlugin();
    const mm = new SettingsViewModel(fresh, { behaviorsFirst: ['focus.behavior.surroundings'] });
    try {
      const row = mm.behaviors.value[0].rows.value[0];
      expect(row.id).toBe('focus.behavior.surroundings');
      expect(row.info.value.enabled).toBe(true);
      expect(row.switch.values.value.on).toBe(true);
    } finally {
      mm.dispose();
      await fresh.dispose();
    }
  });

  it('a switch is `behavior.set-enabled`; Reset is `behavior.reset` (back to the composition’s)', async () => {
    const row = m.behaviors.value[0].rows.value[0];
    const was = row.info.value.enabled;
    row.switch.set('on', !was);
    await settle();
    expect(row.info.value.enabled).toBe(!was);
    expect(m.changed(row.info.value)).toBe(true);
    await m.reset(row.id);
    await settle();
    expect(row.info.value.enabled).toBe(row.info.value.defaults.enabled);
    expect(m.changed(row.info.value)).toBe(false);
    // the switch is on while the behavior is enabled (registered or not yet), off when it failed
    expect(row.switch.values.value.on).toBe(row.info.value.enabled && row.info.value.state !== 'failed');
  });

  it('its options are asked at the first unfold (`behavior.params`); an edit is one `behavior.update` (the changed param)', async () => {
    const form = (await m.paramsOf('focus.behavior.surroundings'))!;
    expect(Object.keys(form.params).length).toBeGreaterThan(0);
    const key = Object.keys(form.params).find((k) => ['number', 'boolean'].includes(form.params[k].type))!;
    expect(key).toBeDefined();
    const steps = plugin.models.history.steps.value.length;
    const now = form.values.value[key];
    form.set(key, (typeof now === 'boolean' ? !now : (now as number) + 1) as never);
    await settle();
    expect(
      (
        plugin.models.behaviors.value.find((b) => b.id === 'focus.behavior.surroundings')!.params as Record<
          string,
          unknown
        >
      )[key],
    ).toBe(form.values.value[key]);
    // a preference: no undo step
    expect(plugin.models.history.steps.value.length).toBe(steps);
    expect(await m.paramsOf('focus.behavior.surroundings')).toBe(form);
  });

  it('a failed behavior says why; its switch tries again', async () => {
    let fail = true;
    await plugin.commands.run('behavior.register', {
      behavior: {
        id: 'test.behavior.bad',
        label: 'A bad one',
        params: {},
        enabled: false,
        triggers: [],
        register() {
          if (fail) throw new Error('broken');
          return { update() {}, dispose() {} };
        },
      },
    });
    const row = m.behaviors.value.flatMap((g) => g.rows.value).find((r) => r.id === 'test.behavior.bad')!;
    await m.setEnabled(row.id, true);
    await settle();
    expect(row.info.value.state).toBe('failed');
    expect(row.info.value.issue?.message).toMatch(/broken/);
    fail = false;
    await m.setEnabled(row.id, true);
    await settle();
    expect(row.info.value.state).toBe('on');
    await plugin.commands.run('behavior.unregister', { id: row.id });
  });
});

describe('Behaviors as they come and go', () => {
  const bad = (id: string, category = 'camera') => ({
    id,
    label: `Probe ${id}`,
    category,
    params: {},
    enabled: false,
    triggers: [],
    register: () => ({ update() {}, dispose() {} }),
  });

  it('one registered later into a shown category joins it; one removed leaves it', async () => {
    const camera = m.behaviors.value.find((g) => g.id === 'camera')!;
    const before = camera.rows.value.length;
    await plugin.commands.run('behavior.register', { behavior: bad('test.behavior.late') });
    // the same group object (a view keyed by it keeps it), its rows grown
    expect(m.behaviors.value.find((g) => g.id === 'camera')).toBe(camera);
    expect(camera.rows.value.map((r) => r.id)).toContain('test.behavior.late');
    await plugin.commands.run('behavior.unregister', { id: 'test.behavior.late' });
    expect(camera.rows.value).toHaveLength(before);
  });

  it('options that could not be read say why, and are asked again', async () => {
    let fail = true;
    await plugin.commands.run('behavior.register', {
      behavior: { ...bad('test.behavior.params', 'test'), params: undefined },
    });
    const run = plugin.commands.run.bind(plugin.commands);
    const spy = vi
      .spyOn(plugin.commands, 'run')
      .mockImplementation(((id: string, args: object, o?: object) =>
        id === 'behavior.params' && fail
          ? Promise.resolve({ ok: false, code: 'failed', message: 'unreadable' })
          : run(id as never, args as never, o as never)) as never);
    try {
      expect(await m.paramsOf('test.behavior.params')).toEqual({ failed: 'unreadable' });
      fail = false;
      expect(await m.paramsOf('test.behavior.params')).not.toEqual({ failed: 'unreadable' });
    } finally {
      spy.mockRestore();
      await plugin.commands.run('behavior.unregister', { id: 'test.behavior.params' });
    }
  });
});

describe('Storage', () => {
  it('without a store: "This viewer keeps nothing between visits"', async () => {
    await m.refreshStorage();
    expect(m.storage.value).toBe('none');
  });

  it('Forget everything asks once, inline: the first press asks, the second forgets', async () => {
    const keeps = await testStructPlugin({
      features: DefaultStructPluginSpec().features,
      replace: true,
      storage: { ...memoryStorage(), keepsBetweenVisits: true },
    });
    const k = new SettingsViewModel(keeps);
    try {
      await k.refreshStorage();
      expect(await k.forgetEverything()).toBeUndefined();
      expect(k.confirming.value).toBe(true);
      expect(await k.forgetEverything()).toBe('Forgot everything this viewer kept');
      expect(k.confirming.value).toBe(false);
      // the question does not outlive a search, a fold (cancelForget) or a reload of the list
      await k.forgetEverything();
      k.query.set('x');
      expect(k.confirming.value).toBe(false);
      k.query.set('');
      await k.forgetEverything();
      await k.refreshStorage();
      expect(k.confirming.value).toBe(false);
      // a press while it forgets does nothing: one clear
      const spy = vi.spyOn(keeps.commands, 'run');
      await k.forgetEverything();
      const first = k.forgetEverything();
      expect(await k.forgetEverything()).toBeUndefined();
      await first;
      expect(spy.mock.calls.filter(([id]) => id === 'storage.clear')).toHaveLength(1);
      spy.mockRestore();
    } finally {
      k.dispose();
      await keeps.dispose();
    }
  });

  it('a press before the list is loaded: no store that keeps, so still no clear', async () => {
    const kept = new State<readonly KeptItem[]>([{ name: 'Theme', value: 'Dark', forget: () => kept.set([]) }]);
    const early = new SettingsViewModel(plugin, { kept });
    const spy = vi.spyOn(plugin.commands, 'run');
    try {
      expect(early.storage.value).toBeUndefined();
      await early.forgetEverything();
      expect(await early.forgetEverything()).toBe('Forgot what this browser kept');
      expect(kept.value).toEqual([]);
      expect(spy.mock.calls.filter(([id]) => id === 'storage.clear')).toHaveLength(0);
    } finally {
      spy.mockRestore();
      early.dispose();
    }
  });

  it('without a store that keeps, Forget everything never clears this visit’s settings', async () => {
    await m.refreshStorage();
    expect(m.storage.value).toBe('none');
    await plugin.commands.run('settings.set', { area: 'layout', values: { theme: 'dark' } });
    const spy = vi.spyOn(plugin.commands, 'run');
    await m.forgetEverything();
    expect(await m.forgetEverything()).toBe('Forgot what this browser kept');
    expect(spy.mock.calls.filter(([id]) => id === 'storage.clear')).toHaveLength(0);
    spy.mockRestore();
    expect(group('appearance').form.values.value.theme).toBe('dark');
    await plugin.commands.run('settings.set', { area: 'layout', values: { theme: 'auto' } });
  });
});
