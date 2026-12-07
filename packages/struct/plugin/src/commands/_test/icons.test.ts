/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Struct*'s glyphs and label words (plugin › Commands, Icons, Label words), headless: `createStructPlugin` alone
// registers them before its commands are made. The modules are loaded afresh (`vi.resetModules`, which runs this file
// isolated): ui's registries start empty, so only the plugin's own calls can fill them (the viewer's tests draw them).

import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import type { StructPlugin } from '../../plugin.js';

let plugin: StructPlugin;
let registeredIcon: (name: string) => string | undefined;
let nameToLabel: (name: string) => string;
let StructIcons: Readonly<Record<string, string>>;
let before: { icon: string | undefined; label: string };

beforeAll(async () => {
  vi.resetModules();
  ({ registeredIcon } = await import('@molstar/ui/icons'));
  ({ nameToLabel } = await import('@molstar/ui/forms/labels'));
  ({ StructIcons } = await import('../icons.js'));
  before = { icon: registeredIcon('cartoon'), label: nameToLabel('rmsdValue') };
  const { testStructPlugin } = await import('../../testing.js');
  const { DefaultStructPluginSpec } = await import('../../default.js');
  plugin = await testStructPlugin({ features: DefaultStructPluginSpec().features, replace: true });
});
afterAll(() => plugin.dispose());

describe('the plugin registers its glyphs and label words', () => {
  it('none before it is made: the registries start empty', () => {
    expect(before).toEqual({ icon: undefined, label: 'Rmsd value' });
  });

  it("every Struct* glyph after createStructPlugin; a command's icon names one (Download structure, structure)", () => {
    for (const [name, glyph] of Object.entries(StructIcons)) expect(registeredIcon(name), name).toBe(glyph);
    const icon = plugin.commands.get('data.load-entry')?.icon;
    expect(icon).toBe('structure');
    expect(registeredIcon(icon!)).toBe(StructIcons.structure);
  });

  it("Struct*'s label words after createStructPlugin", () => {
    expect(nameToLabel('rmsdValue')).toBe('RMSD value');
    expect(nameToLabel('threeTenHelix')).toBe('3-10 helix');
  });
});
