/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';

// The catalog's rows load lazily and `createStructPlugin` awaits them (plugin › Codes): from a fresh module registry
// (the rows not loaded), every message the plugin makes has its text, never the code form. This file resets modules,
// so it runs isolated.
describe('the message texts at creation (plugin › Codes)', () => {
  it('a creation that fails says its text, a composition issue is listed at once, a refused run says its text', async () => {
    vi.resetModules();
    const codes = await import('../codes.js');
    const { testStructPlugin } = await import('../../testing.js');
    expect(codes.codeTextsLoaded()).toBe(false);

    const feature = (id: string, depends: string[] = []) => ({ id, title: id, depends });
    await expect(testStructPlugin({ overrides: { core: null } })).rejects.toMatchObject({
      code: 'struct.compose.core-missing',
      message: 'A spec needs the core feature first',
    });

    const plugin = await testStructPlugin({ features: [feature('b', ['a']), feature('a')] as never });
    expect(codes.codeTextsLoaded()).toBe(true);
    expect(plugin.issues.value.find((i) => i.code === 'struct.compose.dependency-order')?.message).toBe(
      '"a" was moved before "b", which needs it',
    );
    const out = await plugin.commands.run('scene.nothing' as never, {} as never);
    expect(out.ok).toBe(false);
    expect(JSON.stringify(out)).not.toMatch(/struct\.[a-z-]+\.[a-z-]+ \{/);
    await plugin.dispose();
    vi.resetModules();
  });

  it('a catalog chunk that fails to load fails creation once, naming the chunk, and the failure sticks', async () => {
    vi.resetModules();
    vi.doMock('../catalog/index.js', () => {
      throw new Error('no network');
    });
    const codes = await import('../codes.js');
    const first = codes.loadCodeCatalog();
    await expect(first).rejects.toThrow(/catalog chunk\) did not load/);
    expect(codes.loadCodeCatalog()).toBe(first);
    vi.doUnmock('../catalog/index.js');
    vi.resetModules();
  });
});
