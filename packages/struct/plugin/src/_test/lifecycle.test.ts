/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { createStructPlugin } from '../plugin.js';
import { DefaultStructPluginSpec, MinimalStructPluginSpec, type StructFeature } from '../spec.js';
import { fixtureAssets, testStructPlugin } from '../testing.js';
import { testFeature } from './fixture.js';

/** A feature that records what the plugin asks of it, in order. */
function recorder(
  id: string,
  calls: string[],
  options: { failIn?: 'models' | 'commands' | 'init' } = {},
): StructFeature {
  const step = (what: 'models' | 'commands' | 'init') => {
    calls.push(`${id}.${what}`);
    if (options.failIn === what) throw new Error(`${id} broke in ${what}`);
  };
  return {
    id,
    title: id,
    models: () => {
      step('models');
      return {};
    },
    commands: () => {
      step('commands');
      return [];
    },
    init: () => {
      step('init');
      return () => calls.push(`${id}.dispose`);
    },
  };
}

describe('createStructPlugin and dispose', () => {
  it('the minimal and the default spec create in Node with the default ports, and dispose', async () => {
    for (const spec of [MinimalStructPluginSpec(), DefaultStructPluginSpec()]) {
      const plugin = await createStructPlugin(spec, { assets: fixtureAssets() });
      expect(plugin.commands.get('history.undo')).toBeDefined();
      expect(await plugin.settle()).toEqual({ settled: true, pending: [] });
      plugin.dispose();
    }
  });

  it('models, then commands, then each feature’s wiring, in the spec’s order; disposal runs it backwards', async () => {
    const calls: string[] = [];
    const plugin = await testStructPlugin({ features: [recorder('a', calls), recorder('b', calls)] });
    expect(calls).toEqual(['a.models', 'b.models', 'a.commands', 'b.commands', 'a.init', 'b.init']);
    plugin.dispose();
    expect(calls.slice(-2)).toEqual(['b.dispose', 'a.dispose']);
    plugin.dispose();
    expect(calls.filter((c) => c.endsWith('.dispose'))).toHaveLength(2);
  });

  it('EC-241: a creation that fails half way disposes what it made, then rejects with a coded error', async () => {
    for (const failIn of ['models', 'commands', 'init'] as const) {
      const calls: string[] = [];
      const made = testStructPlugin({ features: [recorder('a', calls), recorder('b', calls, { failIn })] });
      await expect(made).rejects.toMatchObject({
        code: 'struct.compose.feature-failed',
        data: { id: 'b' },
        detail: `b broke in ${failIn}`,
      });
      if (failIn === 'init') expect(calls).toContain('a.dispose');
      expect(calls.filter((c) => c === 'b.dispose')).toEqual([]);
    }
  });

  it('a disposed plugin refuses runs with `struct.plugin.disposed` and settles at once', async () => {
    const plugin = await testStructPlugin({ features: [testFeature()] });
    plugin.dispose();
    expect(await plugin.commands.run('test.add', { label: 'a' })).toMatchObject({
      ok: false,
      detail: { code: 'struct.plugin.disposed' },
    });
    expect(await plugin.settle()).toEqual({ settled: true, pending: [] });
  });

  it('EC-240: two plugins in one process have their own commands, history and engine', async () => {
    const fa = testFeature();
    const fb = testFeature();
    const a = await testStructPlugin({ features: [fa] });
    const b = await testStructPlugin({ features: [fb] });
    try {
      await a.commands.run('test.add', { label: 'only-a' });
      expect(a.models.history.steps.value).toHaveLength(1);
      expect(b.models.history.steps.value).toHaveLength(0);
      expect(fa.engine).not.toBe(fb.engine);
      expect(fb.engine?.state.data.cells.size).toBe(1);
    } finally {
      a.dispose();
      b.dispose();
    }
  });

  it('settle waits for a command in flight and names it at its timeout', async () => {
    const plugin = await testStructPlugin({ features: [testFeature()] });
    try {
      const ac = new AbortController();
      const running = plugin.commands.run('test.slow', { label: 's' }, { signal: ac.signal });
      const r = await plugin.settle({ timeoutMs: 30, onTimeout: 'resolve' });
      expect(r.settled).toBe(false);
      expect(r.pending).toContainEqual({ kind: 'command', label: 'test.slow' });
      await expect(plugin.settle({ timeoutMs: 30 })).rejects.toMatchObject({ code: 'struct.plugin.settle-timeout' });
      ac.abort();
      await running;
      expect((await plugin.settle()).settled).toBe(true);
    } finally {
      plugin.dispose();
    }
  });
});
