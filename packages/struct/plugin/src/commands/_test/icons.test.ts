/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Struct*'s glyphs (plugin › Commands, Icons), headless: registered by the plugin before its commands are made, so a
// command's icon names a glyph ui's `Icon` draws (the viewer's tests draw them).

import { registeredIcon } from '@molstar/ui/icons';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { DefaultStructPluginSpec } from '../../default.js';
import type { StructPlugin } from '../../plugin.js';
import { testStructPlugin } from '../../testing.js';
import { StructIcons } from '../icons.js';

let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await testStructPlugin({ features: DefaultStructPluginSpec().features, replace: true });
});
afterAll(() => plugin.dispose());

describe("a command's icon", () => {
  it('names a registered Struct* glyph: Download structure, the structure glyph', () => {
    const icon = plugin.commands.get('data.load-entry')?.icon;
    expect(icon).toBe('structure');
    expect(registeredIcon(icon!)).toBe(StructIcons.structure);
  });

  it('every Struct* glyph is registered under its name', () => {
    for (const [name, glyph] of Object.entries(StructIcons)) expect(registeredIcon(name), name).toBe(glyph);
  });
});
