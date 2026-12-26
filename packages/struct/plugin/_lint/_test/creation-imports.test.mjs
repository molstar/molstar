/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import path from 'node:path';
import { describe, expect, it } from 'vitest';
import { pluginSources, queuedImports } from '../creation-imports.mjs';

// plugin › Lifecycle, Nothing queued
describe('no `init` awaits an `import()`', () => {
  const at = (name) => path.resolve('/s', name);
  const found = (files) =>
    queuedImports(new Map(Object.entries(files).map(([name, text]) => [at(name), text])), at('.'));

  it('holds for the plugin’s sources', () => {
    const sources = pluginSources();
    expect([...sources.values()].filter((s) => /\binit\(ctx/.test(s)).length).toBeGreaterThan(20);
    expect(queuedImports(sources)).toEqual([]);
  });

  it('finds one awaited, returned, or behind a function of the module or another', () => {
    const lib = `const chunk = lazyChunk(() => import('./c.js'));
      export function load() { return chunk().then((m) => m.x); }
      export async function through() { await load(); }`;
    expect(found({ 'a.ts': `export const F = { async init() { const { X } = await import('./x.js'); } };` })).toEqual([
      'a.ts:1',
    ]);
    expect(found({ 'a.ts': `export const F = { init: () => import('./x.js').then(() => undefined) };` })).toHaveLength(
      1,
    );
    expect(found({ 'a.ts': `const p = import('./x.js');\nexport const F = { async init() { await p; } };` })).toEqual([
      'a.ts:2',
    ]);
    expect(
      found({
        'a.ts': `let p; const once = () => { p ??= import('./x.js'); return p; };
          export const F = { async init() { await once(); } };`,
      }),
    ).toEqual(['a.ts:2']);
    expect(
      found({
        'lib.ts': lib,
        'a.ts': `import { through as go } from './lib.js'; export const F = { init: async (ctx) => { await go(ctx); } };`,
      }),
    ).toEqual(['a.ts:1']);
  });

  it('leaves alone what runs later: a handler, a returned disposal, a load nobody waits for', () => {
    expect(
      found({
        'a.ts': `const load = () => import('./x.js');
          export const F = {
            async init(ctx) {
              ctx.listen(async () => { await load(); });
              void load();
              await ctx.ready;
              const off = async () => { await load(); };
              return off;
            },
            commands: () => [{ run: async () => (await import('./run.js')).run() }],
          };`,
      }),
    ).toEqual([]);
  });
});
