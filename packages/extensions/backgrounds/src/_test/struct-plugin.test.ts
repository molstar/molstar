/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { MinimalStructPluginSpec } from '@molstar/struct-plugin/spec-minimal';
import { testStructPlugin } from '@molstar/struct-plugin/testing';
import { afterEach, describe, expect, it } from 'vitest';
import { Backgrounds, BackgroundStyles } from '../struct-plugin.js';

// Backgrounds' Struct* part (plugin › Canvas › Background styles): v5's four styles offered to the canvas background's
// Presets, a pick one `canvas.set` step; the images only named (the engine reads them when drawn), gone with the plugin.

let plugin: StructPlugin | undefined;
afterEach(async () => {
  await plugin?.dispose();
  plugin = undefined;
});

describe('Backgrounds (Struct*)', () => {
  it("offers v5's styles, by v5's names, in v5's order", async () => {
    plugin = await testStructPlugin({ extensions: [Backgrounds] });
    expect(plugin.models.canvas.backgroundStyles.value.map((s) => s.label)).toEqual([
      'Off',
      'Light Radial Gradient',
      'Normal Cells Image',
      'Purple Nebula Skybox',
    ]);
    // the image and the skybox name their files: nothing is read before one is drawn
    const cells = BackgroundStyles[2].style.params as { source: { name: string; params: string } };
    expect(cells.source).toMatchObject({ name: 'url' });
    expect(cells.source.params).toMatch(/cells\.jpg$/);
    const faces = (BackgroundStyles[3].style.params as { faces: { params: Record<string, string> } }).faces.params;
    expect(Object.keys(faces).sort()).toEqual(['nx', 'ny', 'nz', 'px', 'py', 'pz']);
  });

  it('a style picked is the look’s background style: one canvas.set step, undone', async () => {
    plugin = await testStructPlugin({
      features: DefaultStructPluginSpec().features,
      replace: true,
      extensions: [Backgrounds],
    });
    const gradient = BackgroundStyles[1];
    const steps = plugin.models.history.steps.value.length;
    const r = await plugin.commands.run('canvas.set', { look: { background: { style: gradient.style } } } as never);
    expect(r.ok).toBe(true);
    expect(plugin.models.canvas.look().value.background.style).toMatchObject(gradient.style);
    expect(plugin.models.history.steps.value.length).toBe(steps + 1);
    await plugin.commands.run('history.undo');
    expect(plugin.models.canvas.look().value.background.style.name).toBe('off');
  });

  it('its styles go with the plugin; a composition without the canvas offers none and fails nothing', async () => {
    plugin = await testStructPlugin({ extensions: [Backgrounds] });
    const canvas = plugin.models.canvas;
    await plugin.dispose();
    plugin = undefined;
    expect(canvas.backgroundStyles.value).toEqual([]);
    const core = MinimalStructPluginSpec().features.filter((f) => f.id === 'core' || f.id === 'security');
    plugin = await testStructPlugin({ features: core, replace: true, extensions: [Backgrounds] });
    expect((plugin.models as { canvas?: unknown }).canvas).toBeUndefined();
  });
});
