/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Struct*'s glyphs drawn (plugin › Commands, Icons): each through ui's `Icon` by name, as its markup, inside the glyph
// allowlist; every command's icon a name `Icon` knows.

import type { StructPlugin } from '@molstar/struct-plugin';
import { StructIcons } from '@molstar/struct-plugin/commands/icons';
import { Icon, type IconName } from '@molstar/ui/components/icon/icon';
import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import { defaultPlugin } from './fixture.js';

let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await defaultPlugin();
});
afterAll(() => plugin.dispose());

describe("Struct*'s glyphs", () => {
  it('each draws by name as its own markup, never as the unknown', () => {
    const help = Icon({ name: 'circle-help' }).innerHTML;
    for (const [name, glyph] of Object.entries(StructIcons)) {
      const svg = Icon({ name: name as IconName });
      expect(svg.innerHTML, name).toBe(Icon({ name: glyph }).innerHTML);
      expect(svg.innerHTML, name).not.toBe(help);
      expect(svg.children.length, name).toBeGreaterThan(0);
    }
  });

  it("every command's icon is a name Icon draws", () => {
    vi.spyOn(console, 'warn').mockImplementation(() => {});
    const help = Icon({ name: 'circle-help' }).innerHTML;
    const named = plugin.commands.commands.value.filter((c) => c.icon && c.icon !== 'circle-help');
    expect(named.length).toBeGreaterThan(0);
    const unknown = named.filter((c) => Icon({ name: c.icon as IconName }).innerHTML === help).map((c) => c.id);
    expect(unknown).toEqual([]);
  });
});
