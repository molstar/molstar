/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import type { StructPlugin } from '../plugin.js';
import { testStructPlugin } from '../testing.js';
import { testFeature } from './fixture.js';

// A plugin per test: the test feature counts its groups, which holds only from a fresh one.
let plugin: StructPlugin;
beforeEach(async () => {
  plugin = await testStructPlugin({ features: [testFeature()] });
});
afterEach(() => plugin.dispose());

describe('plugin.api (F-API-2)', () => {
  it('runs the same command as `run`, its result by id', async () => {
    const api = plugin.api as unknown as Record<string, Record<string, (a?: object) => Promise<unknown>>>;
    expect(await api.test.add({ label: 'a' })).toMatchObject({ ok: true, value: { count: 1 } });
    expect(await plugin.api.history.undo()).toMatchObject({ ok: true, message: 'Undid Add a group' });
    expect(await plugin.api.history.redo()).toMatchObject({ ok: true, value: { step: expect.any(Number) } });
  });

  it('a helper is made once per name; a camel-cased verb is the kebab-cased id', async () => {
    expect(plugin.api.history.undo).toBe(plugin.api.history.undo);
    const api = plugin.api as unknown as Record<string, Record<string, (a?: object) => Promise<unknown>>>;
    expect(await api.test.add({ label: 'b' })).toMatchObject({ ok: true });
    expect(await api.nothing.thereAtAll()).toMatchObject({ ok: false, code: 'not-found' });
  });

  it('is not a promise (awaiting the api or an area is the object itself)', async () => {
    expect((plugin.api as unknown as { then?: unknown }).then).toBeUndefined();
    expect((plugin.api.history as unknown as { then?: unknown }).then).toBeUndefined();
  });

  it('args are checked as `run` checks them (EC-246)', async () => {
    const r = await plugin.api.history.go({ stp: 1 } as unknown as { step: number });
    expect(r).toMatchObject({ ok: false, code: 'invalid', field: 'stp', allowed: ['step'] });
  });
});
