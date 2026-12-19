/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { ScreenEffect } from '@molstar/graphics/canvas3d/effects/effect';
import { PluginContext } from '@molstar/engine/context';
import { ShaderBackgroundEffect, ShaderBackgroundId } from '../effect.js';
import { ShaderBackground } from '../index.js';
import { type ShaderBackgroundPreset, SkyPreset, WavesPreset } from '../presets.js';
import { ShaderBackgroundPresets } from '../registry.js';

async function createPlugin() {
  const plugin = new PluginContext({ behaviors: [] });
  await plugin.init();
  return plugin;
}

const preset = (id: string): ShaderBackgroundPreset => ({ ...WavesPreset, id, label: id });

/** the ids the listed shader background offers, in order; undefined where none is listed */
function offered(plugin: PluginContext) {
  const effect = plugin.canvas3dEffects.get(ShaderBackgroundId) as ScreenEffect | undefined;
  if (!effect) return undefined;
  const on = (effect.param as PD.Mapped<any>).map('on') as PD.Group<any>;
  return (on.params.preset as PD.Mapped<any>).select.options.map((o: [string, string]) => o[0]);
}

describe("the shader background's presets from registry entries", () => {
  it("lists the entries' presets in one effect, in the order registered, the effect gone with the last", async () => {
    const plugin = await createPlugin();
    expect(offered(plugin)).toBeUndefined();
    let changes = 0;
    plugin.canvas3dEffects.changed.subscribe(() => changes++);
    const undoDefaults = plugin.register(ShaderBackground);
    expect(offered(plugin)).toEqual(['sky', 'stars', 'clouds', 'spotlight', 'waves', 'cell', 'tissue', 'blood']);
    const mine = [preset('mine'), preset('ours')];
    const undoMine = plugin.register(ShaderBackgroundPresets(mine));
    expect(offered(plugin)).toEqual([
      'sky',
      'stars',
      'clouds',
      'spotlight',
      'waves',
      'cell',
      'tissue',
      'blood',
      'mine',
      'ours',
    ]);
    // once per registration
    expect(changes).toBe(2);
    undoDefaults();
    expect(offered(plugin)).toEqual(['mine', 'ours']);
    undoMine();
    expect(offered(plugin)).toBeUndefined();
    expect(changes).toBe(4);
  });

  it('counts a preset registered again, removed with its last undo', async () => {
    const plugin = await createPlugin();
    const mine = preset('mine');
    const undo1 = plugin.register(ShaderBackgroundPresets([mine]));
    const undo2 = plugin.register(ShaderBackgroundPresets([mine]));
    undo1();
    expect(offered(plugin)).toEqual(['mine']);
    undo2();
    expect(offered(plugin)).toBeUndefined();
  });

  it('rejects a different preset of a listed id, an unusable one, and the effect listed directly, registering nothing', async () => {
    const plugin = await createPlugin();
    plugin.register(ShaderBackgroundPresets([preset('mine')]));
    expect(() => plugin.register(ShaderBackgroundPresets([preset('mine')]))).toThrow(
      "Shader background preset 'mine' is already listed by a different provider.",
    );
    // between the presets of one registration too
    expect(() => plugin.register(ShaderBackgroundPresets([preset('twice'), preset('twice')]))).toThrow(
      "Shader background preset 'twice' is listed more than once with different providers.",
    );
    const bad = { ...preset('bad'), params: { mode: PD.Select('a', [['a', 'A']]) as any } };
    expect(() => plugin.register(ShaderBackgroundPresets([bad]))).toThrow(
      "Shader background preset 'bad': the param 'mode' is of a kind",
    );
    // code in neither language
    const empty = { ...preset('empty'), glsl: undefined, wgsl: undefined };
    expect(() => plugin.register(ShaderBackgroundPresets([empty]))).toThrow(
      "Shader background preset 'empty': the preset 'empty' has no code (GLSL, WGSL or both)",
    );
    expect(offered(plugin)).toEqual(['mine']);

    const direct = await createPlugin();
    direct.register({ canvas3d: { effects: [ShaderBackgroundEffect] } });
    expect(() => direct.register(ShaderBackgroundPresets([SkyPreset]))).toThrow(
      `Canvas effect '${ShaderBackgroundId}' is already listed by a different descriptor.`,
    );
    expect(direct.canvas3dEffects.get(ShaderBackgroundId)).toBe(ShaderBackgroundEffect);
  });

  it('keeps one registry per plugin', async () => {
    const a = await createPlugin();
    const b = await createPlugin();
    a.register(ShaderBackgroundPresets([preset('mine')]));
    b.register(ShaderBackground);
    expect(offered(a)).toEqual(['mine']);
    expect(offered(b)?.[0]).toBe('sky');
  });
});
