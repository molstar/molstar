/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { PluginBehavior } from '@molstar/plugin/behavior/behavior';
import { PluginConfig } from '@molstar/plugin/config';
import { afterEach, describe, expect, it } from 'vitest';
import type { StructPlugin, StructPluginInternals } from '../../plugin.js';
import type { StructExtension } from '../../spec.js';
import { testStructPlugin } from '../../testing.js';
import { engineRegistration } from '../registrar.js';
import { StandConfigItem, standIn, standLog } from './stand-in.js';

// plugin › Extensions › Engine hook: `engine` and `engineHook` are an extension's only routes to the engine; the hook
// runs once (at creation, or when it loads or mounts), with the registrar, and what went through it is undone.

let plugin: StructPlugin | undefined;
afterEach(async () => {
  await plugin?.dispose();
  plugin = undefined;
});

const engineOf = (p: StructPlugin) => (p as StructPluginInternals).host.engine;

class StandHandler extends PluginBehavior.Handler {
  register() {}
}
/** A dynamic engine behavior no composition lists (process-wide: made once). */
const StandBehavior = PluginBehavior.create({
  name: 'struct-test-stand-behavior',
  category: 'misc',
  ctor: StandHandler,
  display: { name: 'Stand-in' },
});

describe('the engine hook', () => {
  it('an eager extension’s hook runs once at creation with the engine, the registrar and the models; undone at disposal', async () => {
    const log = standLog();
    plugin = await testStructPlugin({ extensions: [standIn(log)] });
    expect(log.events.filter((e) => e.startsWith('hook'))).toEqual(['hook:engine:models']);
    expect(engineOf(plugin).config.get(StandConfigItem)).toBe(true);
    const engine = engineOf(plugin);
    await plugin.dispose();
    plugin = undefined;
    const at = log.events.indexOf('-hook');
    expect(log.events.slice(at, at + 2)).toEqual(['-hook', '-registrar']);
    expect(engine.config.get(StandConfigItem)).toBe(false);
  });

  it('a mounted extension’s `engine` entries and hook are registered through the registrar and undone on removal', async () => {
    const log = standLog();
    plugin = await testStructPlugin();
    const engine = engineOf(plugin);
    const ext: StructExtension = {
      ...standIn(log, { reader: true }),
      engine: {
        registry: [{ formats: [{ ...engine.dataFormats.get('mmcif')!, name: 'stand', stringExtensions: ['stand'] }] }],
        behaviors: [{ transformer: StandBehavior, defaultParams: {} }],
        config: [[PluginConfig.General.DisablePreserveDrawingBuffer, true]],
      },
    };
    const remove = await plugin.extensions.mount(ext);
    expect(engine.dataFormats.has('stand')).toBe(true);
    expect(engine.state.behaviors.cells.has(StandBehavior.id)).toBe(true);
    expect(engine.config.get(PluginConfig.General.DisablePreserveDrawingBuffer)).toBe(true);
    expect(engine.config.get(StandConfigItem)).toBe(true);
    await remove();
    expect(engine.dataFormats.has('stand')).toBe(false);
    expect(engine.state.behaviors.cells.has(StandBehavior.id)).toBe(false);
    expect(engine.config.get(PluginConfig.General.DisablePreserveDrawingBuffer)).toBe(false);
    expect(engine.config.get(StandConfigItem)).toBe(false);
    expect(log.events.slice(-2)).toEqual(['-hook', '-registrar']);
  });

  it('a hook that throws fails the activation, undoing what it registered before the throw', async () => {
    const log = standLog();
    plugin = await testStructPlugin();
    const engine = engineOf(plugin);
    const ext: StructExtension = {
      ...standIn(log),
      engineHook({ registrar }) {
        registrar.config(StandConfigItem, true);
        throw new Error('no engine for me');
      },
    };
    await expect(plugin.extensions.mount(ext)).rejects.toMatchObject({ code: 'struct.extension.failed' });
    expect(engine.config.get(StandConfigItem)).toBe(false);
    expect(log.events).toEqual([]);
  });

  it('the registrar refuses a registry entry that conflicts with the engine’s, changing nothing', async () => {
    plugin = await testStructPlugin();
    const engine = engineOf(plugin);
    const reg = engineRegistration(engine);
    const before = engine.dataFormats.list.length;
    expect(() => reg.registrar.registryEntry({ formats: [{ ...engine.dataFormats.get('mmcif')! }] })).toThrow();
    expect(engine.dataFormats.list.length).toBe(before);
    await reg.undo();
    await reg.undo();
    expect(engine.dataFormats.has('mmcif')).toBe(true);
  });
});
