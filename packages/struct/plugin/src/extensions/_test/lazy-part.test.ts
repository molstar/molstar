/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { IllustrativeColorThemeProvider } from '@molstar/graphics/theme/color/illustrative';
import type { PluginRegistryEntry } from '@molstar/plugin/spec';
import type { StructPluginInternals } from '../../plugin.js';
import { testStructPlugin } from '../../testing.js';
import { lazyEnginePart } from '../lazy-part.js';

// A built-in's lazy engine part (plugin › Engine › Lazy parts): registered at the first `ensure`, undone with `undo`;
// an `undo` while it loads wins.

const Entry: PluginRegistryEntry = { structure: { themes: { color: [IllustrativeColorThemeProvider] } } };

let q: StructPluginInternals | undefined;
afterEach(async () => {
  await q?.dispose();
  q = undefined;
});

const has = (p: StructPluginInternals) =>
  p.host.engine.representation.structure.themes.colorThemeRegistry.has('illustrative');

describe('lazyEnginePart', () => {
  it('registers once at the first ensure, undoes it with undo', async () => {
    q = (await testStructPlugin()) as StructPluginInternals;
    let loads = 0;
    const part = lazyEnginePart(q.host.engine, async () => {
      loads += 1;
      return { registry: [Entry] };
    });
    expect(has(q)).toBe(false);
    await Promise.all([part.ensure(), part.ensure()]);
    expect(has(q)).toBe(true);
    expect(loads).toBe(1);
    await part.undo();
    expect(has(q)).toBe(false);
  });

  it('an undo while it loads: nothing stays registered, the ensure fails', async () => {
    q = (await testStructPlugin()) as StructPluginInternals;
    let release!: () => void;
    const loaded = new Promise<void>((r) => {
      release = r;
    });
    const part = lazyEnginePart(q.host.engine, async () => {
      await loaded;
      return { registry: [Entry] };
    });
    const ensured = part.ensure();
    await part.undo();
    release();
    await expect(ensured).rejects.toThrow();
    expect(has(q)).toBe(false);
    await expect(part.ensure()).rejects.toThrow();
  });
});
