/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { PluginContext } from '@molstar/plugin/context';
import { describe, expect, it, vi } from 'vitest';
import { CommandRunner } from '../commands/runner.js';
import { manualClock } from '../engine/ports.js';
import { createStructPlugin } from '../plugin.js';
import type { StructFeature } from '../spec.js';
import { DefaultStructPluginSpec } from '../spec-default.js';
import { MinimalStructPluginSpec } from '../spec-minimal.js';
import { fixtureAssets, testStructPlugin } from '../testing.js';
import { groupLabels, testFeature } from './fixture.js';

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
      await plugin.dispose();
    }
  });

  it('models, then commands, then each feature’s wiring, in the spec’s order; disposal runs it backwards', async () => {
    const calls: string[] = [];
    const plugin = await testStructPlugin({ features: [recorder('a', calls), recorder('b', calls)] });
    expect(calls).toEqual(['a.models', 'b.models', 'a.commands', 'b.commands', 'a.init', 'b.init']);
    await plugin.dispose();
    expect(calls.slice(-2)).toEqual(['b.dispose', 'a.dispose']);
    await plugin.dispose();
    expect(calls.filter((c) => c.endsWith('.dispose'))).toHaveLength(2);
  });

  it('EC-241: a creation that fails half way disposes what it made, then rejects with a coded error', async () => {
    for (const failIn of ['models', 'commands', 'init'] as const) {
      const calls: string[] = [];
      let engine: PluginContext | undefined;
      const spy = vi.spyOn(CommandRunner.prototype, 'dispose');
      const seeEngine: StructFeature = {
        id: 'see',
        title: 'See',
        models: (ctx) => {
          engine = ctx.engine;
          return {};
        },
      };
      const made = testStructPlugin({ features: [seeEngine, recorder('a', calls), recorder('b', calls, { failIn })] });
      await expect(made).rejects.toMatchObject({
        code: 'struct.compose.feature-failed',
        data: { id: 'b' },
        detail: `b broke in ${failIn}`,
      });
      if (failIn === 'init') expect(calls).toContain('a.dispose');
      expect(calls.filter((c) => c === 'b.dispose')).toEqual([]);
      // The runner and the engine host it made are disposed too.
      expect(spy).toHaveBeenCalledTimes(1);
      expect((engine as unknown as { disposed: boolean }).disposed).toBe(true);
      spy.mockRestore();
    }
  });

  it('an async `init` is awaited before creation resolves; async disposals are awaited in reverse', async () => {
    const calls: string[] = [];
    const slow = (id: string): StructFeature => ({
      id,
      title: id,
      init: async () => {
        await Promise.resolve();
        calls.push(`${id}.init`);
        return async () => {
          await Promise.resolve();
          calls.push(`${id}.dispose`);
        };
      },
    });
    const plugin = await testStructPlugin({ features: [slow('a'), slow('b')] });
    expect(calls).toEqual(['a.init', 'b.init']);
    await plugin.dispose();
    expect(calls).toEqual(['a.init', 'b.init', 'b.dispose', 'a.dispose']);
  });

  it('dispose stops a run in flight: aborted, its change restored, then the rest disposed', async () => {
    const feature = testFeature();
    const plugin = await testStructPlugin({ features: [feature] });
    const started = feature.slowStarted();
    const running = plugin.commands.run('test.slow', { label: 's' });
    await started;
    expect(groupLabels(feature.engine!)).toEqual(['s']);
    const disposed = plugin.dispose();
    expect(await running).toMatchObject({ ok: false });
    expect(groupLabels(feature.engine!)).toEqual([]);
    await disposed;
  });

  it('dispose stops a group in flight: it ends failed and its checkpoint is restored', async () => {
    const feature = testFeature();
    const plugin = await testStructPlugin({ features: [feature] });
    let inside!: () => void;
    const entered = new Promise<void>((r) => {
      inside = r;
    });
    const group = plugin.commands.group('Held', async ({ run, signal }) => {
      await run('test.add', { label: 'g' });
      inside();
      await new Promise<void>((_, reject) =>
        signal.addEventListener('abort', () => reject(signal.reason), { once: true }),
      );
    });
    await entered;
    expect(groupLabels(feature.engine!)).toEqual(['g']);
    const disposed = plugin.dispose();
    await Promise.race([group, disposed]);
    expect(groupLabels(feature.engine!)).toEqual([]);
    expect(plugin.models.history.steps.value).toEqual([]);
    await disposed;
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

  it('a disposed plugin refuses a group with `struct.plugin.disposed`: its body never runs, no step', async () => {
    const plugin = await testStructPlugin({ features: [testFeature()] });
    plugin.dispose();
    let ran = false;
    const r = await plugin.commands.group('after', async () => {
      ran = true;
    });
    expect(r).toMatchObject({ ok: false, detail: { code: 'struct.plugin.disposed' } });
    expect(ran).toBe(false);
    expect(plugin.models.history.steps.value).toEqual([]);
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

  it('settle on a clock that draws no frames resolves and logs the paused clock once', async () => {
    const clock = Object.assign(manualClock(), { paused: true });
    let engine!: PluginContext;
    const seeEngine: StructFeature = {
      id: 'see',
      title: 'See',
      models: (ctx) => {
        engine = ctx.engine;
        return {};
      },
    };
    const plugin = await testStructPlugin({ features: [seeEngine], clock });
    try {
      // a state animation asks for frames; the paused clock never draws them
      Object.defineProperty(engine.managers.animation, 'isAnimating', { get: () => true });
      for (let i = 0; i < 3; i++) expect((await plugin.settle({ timeoutMs: 1000 })).settled).toBe(true);
      plugin.log.model.flush();
      const said = plugin.log.entries.value.filter((e) => e.code === 'struct.plugin.clock-paused');
      expect(said).toHaveLength(1);
    } finally {
      plugin.dispose();
    }
  });
});
