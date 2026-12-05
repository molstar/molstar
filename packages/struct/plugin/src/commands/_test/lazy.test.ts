/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Lazy commands (plugin › Commands › Lazy): ui's lazy runs (commands §4.2.1) with the plugin's codes.

import { beforeAll, describe, expect, it, vi } from 'vitest';
import { loadCodeCatalog } from '../../reporting/codes.js';
import type { StructCommandContext } from '../types.js';
import { type CommandRuns, lazyCommands } from '../lazy.js';

const stub = (id: string) => ({ id, title: id, category: 'Test', effect: 'read' as const });
const run = (c: ReturnType<typeof lazyCommands>[number]) =>
  c.run({}, {} as StructCommandContext, new AbortController().signal, {});

describe('lazyCommands', () => {
  beforeAll(loadCodeCatalog); // the messages asserted below are the catalog's
  it('runs the chunk run of its id; the chunk is loaded and made once', async () => {
    const load = vi.fn(async () => ({}));
    const make = vi.fn((): CommandRuns => ({ 'x.a': async () => ({ data: 1 }), 'x.b': async () => ({ data: 2 }) }));
    const [a, b] = lazyCommands([stub('x.a'), stub('x.b')], load, make);
    expect((await run(a)).data).toBe(1);
    expect((await run(b)).data).toBe(2);
    expect(load).toHaveBeenCalledTimes(1);
    expect(make).toHaveBeenCalledTimes(1);
  });

  it('an id the chunk lacks is a coded error, not a TypeError', async () => {
    const [a] = lazyCommands(
      [stub('x.a')],
      async () => ({}),
      () => ({}),
    );
    await expect(run(a)).rejects.toMatchObject({ code: 'struct.data.chunk-failed' });
  });

  it('a dispose during the load makes nothing over the gone models', async () => {
    let resolve!: (m: object) => void;
    let alive = true;
    const make = vi.fn((): CommandRuns => ({ 'x.a': async () => ({}) }));
    const [a] = lazyCommands(
      [stub('x.a')],
      () => new Promise<object>((r) => (resolve = r)),
      make,
      () => alive,
    );
    const pending = run(a);
    alive = false;
    resolve({});
    await expect(pending).rejects.toMatchObject({ code: 'struct.plugin.disposed' });
    expect(make).not.toHaveBeenCalled();
  });

  it('a failed load is struct.data.chunk-failed, and the next run loads again', async () => {
    const load = vi.fn().mockRejectedValueOnce(new Error('offline')).mockResolvedValue({});
    const [a] = lazyCommands([stub('x.a')], load, () => ({ 'x.a': async () => ({ data: 1 }) }));
    await expect(run(a)).rejects.toMatchObject({ code: 'struct.data.chunk-failed' });
    expect((await run(a)).data).toBe(1);
  });
});
