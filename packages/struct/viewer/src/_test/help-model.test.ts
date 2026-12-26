/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Binding } from '@molstar/core/util/binding';
import { memoryStorage, type StructBehavior, type StructPlugin } from '@molstar/struct-plugin';
import { MemoryStorageArea } from '@molstar/struct-plugin/persistence/storage';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { testStructPlugin } from '@molstar/struct-plugin/testing';
import { KeyPlatform } from '@molstar/ui/keys/keys';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { personKeys, remapUpdate } from '@molstar/struct-plugin/features/keys/remap';
import { afterAll, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { cameraBindings, HelpModel } from '../views/help/help-model.js';
import { DefaultHelpReaders as readers } from '../views/help/help-tab.js';

// Help's model headless (viewer › Help): the Basics and the keys by area under one search, Change keys as the keys
// behavior's table (one step, kept), conflicts naming the one that runs, Reset; the canvas's camera gestures read from
// the engine and its clicks by mode from the active gesture behaviors' `explain`, a replacement's own lines included.

// the keys as a Mac shows them (⇧, ⌥) on every machine: set before each test, the machine's own put back after the
// file (a test's own change undone by the next `beforeEach`; CI's Linux and Windows read Shift and Alt)
const mac = KeyPlatform.mac;
beforeEach(() => {
  KeyPlatform.mac = true;
});
afterAll(() => {
  KeyPlatform.mac = mac;
});

const make = (more: Parameters<typeof testStructPlugin>[0] = {}) =>
  testStructPlugin({ features: DefaultStructPluginSpec().features, replace: true, ...more });
const person =
  (p: StructPlugin) =>
  (id: string, args: object = {}) =>
    (
      p.commands as unknown as { run(id: string, a: object, o: object): ReturnType<StructPlugin['commands']['run']> }
    ).run(id, args, { origin: 'person' });

let plugin: StructPlugin;
let model: HelpModel;
const area = new MemoryStorageArea();
beforeAll(async () => {
  KeyPlatform.mac = true;
  plugin = await make({ storage: memoryStorage({ area }) });
  model = new HelpModel(plugin, person(plugin), readers);
});
afterAll(async () => {
  model.dispose();
  await plugin.dispose();
});

const areaIds = () => model.keys.areas.value.map((a) => `${a.title}/${a.scope}`);
const commandsIn = (title: string) =>
  model.keys.areas.value.filter((a) => a.title === title).flatMap((a) => a.commands.map((c) => c.id));

describe('Help’s keys and Basics (viewer › Help)', () => {
  it('lists the command keys by area and scope; the canvas’s apart from the global ones', () => {
    model.keys.query.set('');
    expect(commandsIn('History')).toEqual(expect.arrayContaining(['history.undo', 'history.redo']));
    expect(areaIds()).toContain('Camera/canvas');
    // several keys per command: the default's list (B or alt+←)
    const back = plugin.commands.get('camera.back')!;
    expect(plugin.commands.shortcuts(back).length).toBe(2);
  });

  it('one search over the keys and the Basics: titles, aliases and keys as shown', () => {
    model.keys.query.set('undo');
    expect(model.basics.value.map((b) => b.id)).toEqual(['undo']);
    expect(commandsIn('History')).toContain('history.undo');
    expect(areaIds()).not.toContain('Camera/canvas');
    model.keys.query.set('⌘Z');
    expect(model.basics.value.map((b) => b.id)).toEqual(['undo']);
    model.keys.query.set('drop file');
    expect(model.basics.value.map((b) => b.id)).toEqual(['load']);
    model.keys.query.set('');
    expect(model.basics.value.map((b) => b.id)).toEqual([
      'load',
      'select',
      'focus',
      'color',
      'show-as',
      'image',
      'commands',
      'undo',
    ]);
  });

  it('a remap is one `behavior.update` of the person, kept; the keymap follows; a taken key is a conflict naming the one that runs; Reset', async () => {
    const keys = model.keys;
    const undo = plugin.commands.get('history.undo')!;
    const updates: string[] = [];
    const sub = plugin.events.command.subscribe((e) => {
      if (e.id === 'behavior.update') updates.push(e.origin);
    });
    try {
      keys.record('history.undo');
      await keys.recorded({ key: 'u', alt: true });
      expect(updates).toEqual(['person']);
      expect(plugin.commands.shortcuts(undo)).toEqual([{ key: 'u', alt: true }]);
      expect(plugin.models.settings.get('behaviors')).toEqual({
        'core.behavior.keys': { params: { table: { 'history.undo': 'alt+u' } } },
      });
      expect(keys.remapped.value.has('history.undo')).toBe(true);
      expect(keys.said.value).toBe('Undo: ⌥U.');
      expect(keys.conflicts.value).toEqual([]);

      // to a taken key (Redo's): the conflict names the one that runs, the person's remap over a command's own
      keys.record('history.undo');
      await keys.recorded({ key: 'z', mod: true, shift: true });
      const c = keys.conflicts.value.find((x) => x.commands.some((y) => y.id === 'history.undo'));
      expect(c?.commands.map((x) => x.id)).toEqual(['history.undo', 'history.redo']);
      expect(keys.said.value).toBe('Undo: ⇧⌘Z, also used by Redo.');

      // another key added beside it (several keys per command)
      keys.record('history.undo', 'add');
      await keys.recorded({ key: 'u', alt: true });
      expect(plugin.commands.shortcuts(undo).length).toBe(2);

      // Reset: the person's entry gone, the command's own key back, nothing kept
      await keys.reset('history.undo');
      expect(plugin.commands.shortcuts(undo)).toEqual([{ key: 'z', mod: true }]);
      expect(keys.conflicts.value.some((x) => x.commands.some((y) => y.id === 'history.undo'))).toBe(false);
      expect(personKeys(plugin.models.settings).value).toEqual({});
      expect(keys.said.value).toBe('Undo: ⌘Z again.');
    } finally {
      sub.unsubscribe();
    }
  });

  it('a canvas key over a global one is listed as a shadow under the conflicts', async () => {
    const keys = model.keys;
    keys.record('history.undo');
    await keys.recorded({ key: 'f' });
    const s = keys.shadows.value.find((x) => x.shadowed.some((c) => c.id === 'history.undo'));
    expect(s?.scope).toBe('canvas');
    expect(s?.runs.id).toBe('camera.frame');
    await keys.resetAll();
    expect(keys.shadows.value.some((x) => x.shadowed.some((c) => c.id === 'history.undo'))).toBe(false);
  });

  it('a kept remap of a command no longer composed: said once, never listed, and Reset all forgets it', async () => {
    const kept = new MemoryStorageArea();
    const first = await make({ storage: memoryStorage({ area: kept }) });
    await person(first)('behavior.update', remapUpdate({ 'gone.command': ['j'], 'camera.reset': ['k'] }));
    await first.dispose();
    const next = await make({ storage: memoryStorage({ area: kept }) });
    const m = new HelpModel(next, person(next), readers);
    try {
      expect(next.issues.value.filter((i) => i.code === 'struct.keys.missing-command').map((i) => i.message)).toEqual([
        expect.stringContaining('gone.command'),
      ]);
      expect(m.keys.listed.value.some((c) => c.id === 'gone.command')).toBe(false);
      expect(m.keys.remapped.value.has('gone.command')).toBe(true);
      await m.keys.resetAll();
      expect(personKeys(next.models.settings).value).toEqual({});
      expect(next.commands.shortcuts(next.commands.get('camera.reset')!)).toEqual([{ key: 'r' }]);
    } finally {
      m.dispose();
      await next.dispose();
    }
  });

  it('a remap is read at the next start (a preference), and Reset all forgets every one', async () => {
    const kept = new MemoryStorageArea();
    const first = await make({ storage: memoryStorage({ area: kept }) });
    const one = new HelpModel(first, person(first), readers);
    one.keys.record('camera.reset');
    await one.keys.recorded({ key: 'k' });
    one.dispose();
    await first.dispose();
    const next = await make({ storage: memoryStorage({ area: kept }) });
    const again = new HelpModel(next, person(next), readers);
    try {
      expect(next.commands.shortcuts(next.commands.get('camera.reset')!)).toEqual([{ key: 'k' }]);
      expect(again.keys.remapped.value.has('camera.reset')).toBe(true);
      await again.keys.resetAll();
      expect(next.commands.shortcuts(next.commands.get('camera.reset')!)).toEqual([{ key: 'r' }]);
      expect(again.keys.remapped.value.size).toBe(0);
    } finally {
      again.dispose();
      await next.dispose();
    }
  });
});

describe('the canvas’s bindings, read (viewer › Help)', () => {
  it('the camera’s gestures are the plugin’s bindings of it, never copied', () => {
    const engine = Object.values(plugin.config.camera.bindings)
      .filter((b) => !Binding.isEmpty(b))
      .map((b) => b.action);
    const shown = model.camera.bindings.map((b) => b.action);
    expect(shown.length).toBeGreaterThan(5);
    for (const a of shown) expect(engine).toContain(a);
    expect(model.camera.bindings.find((b) => b.action === 'Rotate')).toMatchObject({ input: ['Drag'] });
    expect(model.camera.bindings.find((b) => b.action === 'Zoom')).toMatchObject({ input: ['Wheel'] });
    expect(model.camera.bindings.find((b) => b.action === 'Move up')).toMatchObject({ input: ['Page Up'] });
    // a binding a host changes is what Help shows
    const custom = cameraBindings(readers, { spin: Binding([Binding.TriggerKey('KeyJ')], 'Spin', '') }, false);
    expect(custom.bindings).toEqual([{ action: 'Spin', input: ['J'] }]);
  });

  it('what a click does, by mode, from the bindings behavior’s `explain` (titles of its commands)', () => {
    const t = model.clicks.value[0];
    expect(t.modes).toEqual(['Interact', 'Select']);
    const row = (input: string) => t.rows.find((r) => r.input.join(' ') === input)?.actions;
    const title = (id: string) => plugin.commands.get(id)!.title;
    expect(row('Click')).toEqual([
      expect.stringContaining(title('focus.toggle')),
      expect.stringContaining(title('selection.toggle')),
    ]);
    expect(row('⇧ Click')).toEqual([title('selection.extend'), title('selection.extend')]);
    expect(row('Click on nothing')).toEqual([title('focus.leave'), title('selection.clear')]);
    // a tool's line is said beside the bindings' (both claim a click)
    expect(row('Click')?.[0]).toContain('The tool’s pick, while one is on');
  });

  it('follows the table (a host’s update) and a replaced gesture behavior’s own lines; a host’s own beside them', async () => {
    const Inspect: StructBehavior<{ table: Record<string, string | null> }> = {
      id: 'core.behavior.pointer-bindings',
      label: 'A click inspects',
      params: { table: PD.Value<Record<string, string | null>>({}) },
      triggers: [{ gesture: 'canvas.click' }],
      explain: () => [{ trigger: 'canvas.click', label: 'Inspect' }],
      register: () => ({ update: () => {}, unregister: () => {} }),
    };
    const Measure: StructBehavior = {
      id: 'host.behavior.measure-on-dblclick',
      label: 'A double click measures',
      params: {},
      triggers: [{ gesture: 'canvas.dblclick' }],
      explain: () => [{ trigger: 'canvas.dblclick+shift@select', label: 'Measure' }],
      register: () => ({ update: () => {}, unregister: () => {} }),
    };
    const p = await make({ overrides: { 'core.behavior.pointer-bindings': Inspect as never } });
    const m = new HelpModel(p, person(p), readers);
    try {
      const rows = () => m.clicks.value[0].rows.map((r) => `${r.input.join(' ')}: ${r.actions.join(' | ')}`);
      expect(rows()[0]).toMatch(/^Click: Inspect; The tool’s pick, while one is on \| Inspect; The tool’s pick/);
      expect(rows().some((r) => r.startsWith('Click on nothing'))).toBe(false);
      expect((await p.behaviors.register(Measure)).ok).toBe(true);
      expect(rows()).toContain('⇧ Double click:  | Measure');
    } finally {
      m.dispose();
      await p.dispose();
    }
    // the default bindings' table updated by a host: Help follows
    await plugin.behaviors.update(
      'core.behavior.pointer-bindings' as never,
      {
        table: { 'canvas.click@interact': 'camera.reset' },
      } as never,
    );
    expect(model.clicks.value[0].rows[0].actions[0]).toContain(plugin.commands.get('camera.reset')!.title);
    await plugin.behaviors.reset('core.behavior.pointer-bindings' as never);
    await plugin.behaviors.update(
      'core.behavior.pointer-bindings' as never,
      {
        table: { 'canvas.click@interact': undefined },
      } as never,
    );
  });
});
