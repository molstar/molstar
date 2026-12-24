/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { addGroups, groupLabels, testFeature } from '../../_test/fixture.js';
import type { StructFeature } from '../../spec.js';
import type { StructPluginInternals } from '../../plugin.js';
import { testStructPlugin } from '../../testing.js';

// One plugin for the file (plugin › Testing): each test starts from an empty tree and history.
const feature = testFeature();
let plugin: StructPluginInternals;
const engine = () => feature.engine!;

beforeAll(async () => {
  plugin = (await testStructPlugin({ features: [feature] })) as StructPluginInternals;
});
afterAll(() => plugin.dispose());
beforeEach(async () => {
  await plugin.settle();
  const b = engine().state.data.build();
  for (const ref of engine().state.data.tree.children.get('-=root=-').toArray()) b.delete(ref);
  await engine().runTask(engine().state.data.updateTree(b));
  feature.counter.value = 0;
  plugin.models.history.clear();
});

describe('the runner', () => {
  it('a commit run is one undo step, restored by undo and put back by redo', async () => {
    const r = await plugin.commands.run('test.add', { label: 'a' });
    expect(r).toMatchObject({ ok: true, value: { count: 1 }, message: 'Added a' });
    expect(plugin.models.history.steps.value.map((s) => s.label)).toEqual(['Add a group']);
    expect(await plugin.commands.run('history.undo')).toMatchObject({ ok: true, value: { step: expect.any(Number) } });
    expect(groupLabels(engine())).toEqual([]);
    expect(await plugin.api.history.redo()).toMatchObject({ ok: true });
    expect(groupLabels(engine())).toEqual(['a']);
  });

  it("a run given a scope only is its scope's origin, as the runner reads it (`runOrigin`): its step's origin too", async () => {
    await plugin.commands.run('test.add', { label: 'h' }, { scope: { origin: 'host' } });
    expect(plugin.models.history.steps.value[0]?.origin.kind).toBe('host');
    await plugin.commands.run('test.add', { label: 'p' });
    expect(plugin.models.history.steps.value[0]?.origin.kind).toBe('person');
  });

  it('a step says what it changed (its run’s target); history.go 0 goes before every step (History’s Start)', async () => {
    await plugin.commands.run('test.add', { label: 'a' });
    await plugin.commands.run('test.add', { label: 'b' });
    expect(plugin.models.history.steps.value.map((s) => s.target)).toEqual(['b', 'a']);
    expect(await plugin.commands.run('history.go', { step: 0 })).toMatchObject({ ok: true });
    expect(groupLabels(engine())).toEqual([]);
    expect(plugin.models.history.redoable.value).toHaveLength(2);
  });

  it('history.go is refused up front: while a change runs (blocked), a step not to move to (invalid), no step at all', async () => {
    expect(await plugin.commands.run('history.go', { step: 0 })).toMatchObject({
      ok: false,
      code: 'blocked',
      detail: { code: 'struct.history.nothing-to-undo' },
    });
    await plugin.commands.run('test.add', { label: 'a' });
    await plugin.commands.run('test.add', { label: 'b' });
    const [latest] = plugin.models.history.steps.value;
    expect(await plugin.commands.run('history.go', { step: 999 })).toMatchObject({
      ok: false,
      code: 'invalid',
      detail: { code: 'struct.history.not-in-history' },
    });
    expect(await plugin.commands.run('history.go', { step: latest.id })).toMatchObject({
      ok: false,
      code: 'invalid',
      detail: { code: 'struct.history.latest' },
    });
    // a change running: refused, not thrown
    const ac = new AbortController();
    const started = feature.slowStarted();
    const running = plugin.commands.run('test.slow', { label: 's' }, { signal: ac.signal });
    await started;
    const go = await plugin.commands.run('history.go', { step: 0 });
    expect(go).toMatchObject({ ok: false, code: 'blocked', detail: { code: 'struct.history.unsafe' } });
    ac.abort();
    await running;
    expect(groupLabels(engine())).toEqual(['a', 'b']);
  });

  it('EC-9: the same call twice changes nothing the second time and adds no step', async () => {
    await plugin.commands.run('test.add', { label: 'a' });
    const again = await plugin.commands.run('test.add', { label: 'a' });
    expect(again).toMatchObject({ ok: true, result: { changed: false } });
    expect(plugin.models.history.steps.value).toHaveLength(1);
  });

  it('F-HIST-1: a run that throws restores its checkpoint, the engine tree and the levels, and fails with its code', async () => {
    const r = await plugin.commands.run('test.fail', { label: 'x' });
    expect(r).toMatchObject({ ok: false, code: 'failed', detail: { code: 'struct.test.failed' } });
    expect(groupLabels(engine())).toEqual([]);
    expect(feature.counter.value).toBe(0);
    expect(plugin.models.history.steps.value).toHaveLength(0);
  });

  it('a failed run’s log entry offers Retry: its command and arguments (plugin › Reporting › Log)', async () => {
    await plugin.commands.run('test.fail', { label: 'x' });
    plugin.models.log.flush();
    const entry = plugin.models.log.entries.value.filter((e) => e.code === 'struct.test.failed').at(-1);
    expect(entry?.action).toEqual({ label: 'Retry', command: 'test.fail', params: { label: 'x' } });
  });

  it('an aborted run restores its checkpoint and is `aborted`', async () => {
    const ac = new AbortController();
    const started = feature.slowStarted();
    const running = plugin.commands.run('test.slow', { label: 's' }, { signal: ac.signal });
    await started;
    expect(groupLabels(engine())).toEqual(['s']);
    ac.abort();
    expect(await running).toMatchObject({ ok: false, code: 'aborted' });
    expect(groupLabels(engine())).toEqual([]);
  });

  it('a group is one step, all or nothing', async () => {
    const ok = await plugin.commands.group('Two groups', async ({ run }) => {
      await run('test.add', { label: 'a' });
      await run('test.add', { label: 'b' });
      return 2;
    });
    expect(ok).toMatchObject({ ok: true, value: 2 });
    expect(plugin.models.history.steps.value.map((s) => s.label)).toEqual(['Two groups']);
    const failed = await plugin.commands.group('Half', async ({ run }) => {
      await run('test.add', { label: 'c' });
      await run('test.fail', { label: 'd' });
    });
    expect(failed).toMatchObject({ ok: false, detail: { code: 'struct.test.failed' } });
    expect(groupLabels(engine())).toEqual(['a', 'b']);
    expect(plugin.models.history.steps.value).toHaveLength(1);
    await plugin.commands.run('history.undo');
    expect(groupLabels(engine())).toEqual([]);
  });

  it('EC-134: a gesture with one coalescing key is one step, its checkpoint taken at the first run', async () => {
    for (let i = 0; i < 5; i++) await plugin.commands.run('test.bump', { by: 1 }, { gesture: 'drag-1' });
    expect(feature.counter.value).toBe(5);
    expect(plugin.models.history.steps.value).toHaveLength(1);
    await plugin.commands.run('test.bump', { by: 1 }, { gesture: 'drag-2' });
    expect(plugin.models.history.steps.value).toHaveLength(2);
    await plugin.commands.run('history.undo');
    await plugin.commands.run('history.undo');
    expect(feature.counter.value).toBe(0);
  });

  it('EC-130: undo is refused while a commit is in flight', async () => {
    const ac = new AbortController();
    const started = feature.slowStarted();
    const running = plugin.commands.run('test.slow', { label: 's' }, { signal: ac.signal });
    await started;
    expect(await plugin.commands.run('history.undo')).toMatchObject({ ok: false, code: 'blocked' });
    ac.abort();
    await running;
  });

  it('nothing to undo or redo is `blocked` with its code', async () => {
    expect(await plugin.commands.run('history.undo')).toMatchObject({
      ok: false,
      code: 'blocked',
      detail: { code: 'struct.history.nothing-to-undo' },
    });
    expect(await plugin.commands.run('history.redo')).toMatchObject({
      ok: false,
      code: 'blocked',
      detail: { code: 'struct.history.nothing-to-redo' },
    });
  });

  it('history.go undoes and redoes to a step', async () => {
    for (const label of ['a', 'b', 'c']) await plugin.commands.run('test.add', { label });
    const [, b] = plugin.models.history.steps.value;
    await plugin.commands.run('history.go', { step: b.id });
    expect(groupLabels(engine())).toEqual(['a', 'b']);
    expect(await plugin.commands.run('history.go', { step: 999 })).toMatchObject({
      ok: false,
      detail: { code: 'struct.history.not-in-history' },
    });
  });

  it('history.go to the latest step is refused (`struct.history.latest`)', async () => {
    await plugin.commands.run('test.add', { label: 'a' });
    const [latest] = plugin.models.history.steps.value;
    expect(await plugin.commands.run('history.go', { step: latest.id })).toMatchObject({
      ok: false,
      detail: { code: 'struct.history.latest' },
    });
  });

  it('EC-133: a change outside commands makes the earlier steps unsafe (`struct.history.unsafe`)', async () => {
    await plugin.commands.run('test.add', { label: 'a' });
    plugin.models.history.invalidate('An extension changed the data');
    expect(await plugin.commands.run('history.undo')).toMatchObject({
      ok: false,
      code: 'blocked',
      detail: { code: 'struct.history.unsafe' },
      message: 'An extension changed the data',
    });
  });

  it('an undo past `config.history.applyBudgetMs` is said (`struct.history.slow-step`)', async () => {
    const slow = (await testStructPlugin({
      features: [testFeature()],
      config: { history: { applyBudgetMs: -1 } },
    })) as StructPluginInternals;
    try {
      await slow.commands.run('test.bump', { by: 1 });
      await slow.commands.run('history.undo');
      slow.log.model.flush();
      expect(slow.log.entries.value.map((e) => e.code)).toContain('struct.history.slow-step');
      // each names its own step: the one undone, the one put back, the run that failed
      await slow.commands.run('test.add', { label: 'a' });
      await slow.commands.run('history.undo');
      await slow.commands.run('history.redo');
      await slow.commands.run('test.fail', { label: 'x' });
      slow.log.model.flush();
      // summed by step: a line says its ms, so two of one step are one entry only when they took the same
      const said = new Map<string | undefined, number>();
      for (const e of slow.log.entries.value)
        if (e.code === 'struct.history.slow-step') {
          const step = /"(.*)"/.exec(e.text)?.[1];
          said.set(step, (said.get(step) ?? 0) + (e.count ?? 1));
        }
      expect([...said]).toEqual([
        ['Bump the counter', 1],
        ['Add a group', 2],
        ['Add a group, then fail', 1],
      ]);
    } finally {
      slow.dispose();
    }
  });

  it('EC-131: a step past `config.history.limit` is too old to undo', async () => {
    const small = (await testStructPlugin({
      features: [testFeature()],
      config: { history: { limit: 2 } },
    })) as StructPluginInternals;
    try {
      for (let i = 0; i < 3; i++) await small.commands.run('test.bump', { by: 1 });
      expect((await small.commands.run('history.undo')).ok).toBe(true);
      expect((await small.commands.run('history.undo')).ok).toBe(true);
      expect(await small.commands.run('history.undo')).toMatchObject({
        ok: false,
        code: 'blocked',
        detail: { code: 'struct.history.too-old' },
      });
    } finally {
      small.dispose();
    }
  });

  it('EC-132: checkpoints past `config.history.maxCheckpointBytes` shrink the window, said once', async () => {
    const small = (await testStructPlugin({
      features: [testFeature()],
      config: { history: { maxCheckpointBytes: 1 } },
    })) as StructPluginInternals;
    try {
      await small.commands.run('test.bump', { by: 1 });
      await small.commands.run('test.bump', { by: 1 });
      expect(small.models.history.limits.checkpoints).toBe(1);
      const said = small.log.entries.value.filter((e) => e.code === 'struct.history.checkpoints-dropped');
      small.log.model.flush();
      expect(small.log.entries.value.filter((e) => e.code === 'struct.history.checkpoints-dropped')).toHaveLength(1);
      expect(said.length).toBeLessThanOrEqual(1);
    } finally {
      small.dispose();
    }
  });

  it('struct.command.effect: a `view` run that changed the document is reported; a `read` run that did not is not', async () => {
    await plugin.commands.run('test.count');
    await plugin.commands.run('test.sneaky', { label: 'z' });
    plugin.log.model.flush();
    const effects = plugin.log.entries.value.filter((e) => e.code === 'struct.command.effect');
    expect(effects.map((e) => e.context?.command)).toEqual(['test.sneaky']);
  });

  it('struct.command.effect: an undo that overlaps a `read` run is not laid at its door', async () => {
    let release!: () => void;
    const held = new Promise<void>((r) => (release = r));
    const slow: StructFeature = {
      id: 'slow-read',
      title: 'Slow read',
      commands: () => [
        {
          id: 'test.slow-read',
          title: 'Slow read',
          category: 'Test',
          effect: 'read' as const,
          async run() {
            await held;
            return {};
          },
        },
      ],
    };
    const p = (await testStructPlugin({ features: [testFeature(), slow] })) as StructPluginInternals;
    try {
      await p.commands.run('test.bump', { by: 1 });
      const read = p.commands.run('test.slow-read' as never);
      expect((await p.commands.run('history.undo')).ok).toBe(true);
      release();
      expect((await read).ok).toBe(true);
      p.log.model.flush();
      expect(p.log.entries.value.filter((e) => e.code === 'struct.command.effect')).toEqual([]);
    } finally {
      await p.dispose();
    }
  });

  it('`restores`: an output the runner puts back (the tree, every level), never checked (a video playing a story)', async () => {
    const restoring: StructFeature = {
      id: 'restoring',
      title: 'Restoring',
      commands: (ctx) =>
        (['test.restores', 'test.unsaid'] as const).map((id) => ({
          id,
          title: id,
          category: 'Test',
          effect: 'output' as const,
          ...(id === 'test.restores' ? { restores: true } : {}),
          async run() {
            await addGroups(ctx.engine, [id]);
            return {};
          },
        })),
    };
    const p = (await testStructPlugin({ features: [restoring] })) as StructPluginInternals;
    try {
      const steps = p.models.history.steps.value.length;
      await p.commands.run('test.restores' as never);
      // the runner put the document back (History's checkpoint, no step)
      expect(groupLabels(p.host.engine)).toEqual([]);
      expect(p.models.history.steps.value.length).toBe(steps);
      await p.commands.run('test.unsaid' as never);
      expect(groupLabels(p.host.engine)).toEqual(['test.unsaid']);
      p.log.model.flush();
      const effects = p.log.entries.value.filter((e) => e.code === 'struct.command.effect');
      expect(effects.map((e) => e.context?.command)).toEqual(['test.unsaid']);
    } finally {
      await p.dispose();
    }
  });

  it('`restores`: a restore that fails is a warning (struct.command.restore-failed), never the run’s outcome', async () => {
    let n = 0;
    const failing: StructFeature = {
      id: 'failing',
      title: 'Failing',
      init(ctx) {
        ctx.checkpoint.add({
          id: 'failing-level',
          revision: () => n,
          checkpoint: () => n,
          restore: () => {
            throw new Error('cannot put it back');
          },
        });
        return undefined;
      },
      commands: () => [
        {
          id: 'test.restores-bump',
          title: 'Bump and restore',
          category: 'Test',
          effect: 'output' as const,
          restores: true,
          async run() {
            n++;
            return {};
          },
        },
      ],
    };
    const p = (await testStructPlugin({ features: [failing] })) as StructPluginInternals;
    try {
      expect((await p.commands.run('test.restores-bump' as never)).ok).toBe(true);
      p.log.model.flush();
      const entry = p.log.entries.value.find((e) => e.code === 'struct.command.restore-failed');
      expect(entry?.text).toBe('"test.restores-bump" could not put the document back: cannot put it back');
    } finally {
      await p.dispose();
    }
  });

  it('a need missing is `blocked` with `struct.command.needs-missing` and the needs', async () => {
    expect(await plugin.commands.run('test.needy')).toMatchObject({
      ok: false,
      code: 'blocked',
      detail: { code: 'struct.command.needs-missing', data: { needs: ['page'] } },
    });
  });

  it('a guard refuses a run before it starts, with its code (the seam the link guard uses; `url`, as the security feature guards `link` itself)', async () => {
    const remove = plugin.runner.addGuard((command, options) =>
      options.origin === 'url' && command.effect === 'commit'
        ? { message: 'Not from a link', code: 'struct.test.unsafe' }
        : undefined,
    );
    try {
      expect(await plugin.commands.run('test.add', { label: 'l' }, { origin: 'url' })).toMatchObject({
        ok: false,
        detail: { code: 'struct.test.unsafe' },
      });
      expect(groupLabels(engine())).toEqual([]);
      expect((await plugin.commands.run('test.count', {}, { origin: 'url' })).ok).toBe(true);
    } finally {
      remove();
    }
  });

  it('the read scope is the lane run’s origin while it runs (its `scope` option over it), and none after', async () => {
    expect(await plugin.commands.run('test.scope', {}, { origin: 'url' })).toMatchObject({ value: { origin: 'url' } });
    const scope = { origin: 'file' as const, allowedHosts: ['example.org'] };
    expect(await plugin.commands.run('test.scope', {}, { origin: 'file', scope })).toMatchObject({ value: scope });
    expect(await plugin.commands.run('test.scope')).toMatchObject({ value: { origin: 'person' } });
    expect(plugin.runner.scope()).toBeUndefined();
  });
});

describe('a group’s finish work (plugin › Lifecycle)', () => {
  it('`stop()` while it runs aborts its signal, and the stop resolves', async () => {
    let signal: AbortSignal | undefined;
    let started!: () => void;
    const running = new Promise<void>((r) => {
      started = r;
    });
    const own = testFeature({ id: 'finish-test' });
    const init = own.init!;
    own.init = (ctx) => {
      const off = ctx.runs.finish(async (s) => {
        signal = s;
        started();
        await new Promise<void>((r) => s.addEventListener('abort', () => r(), { once: true }));
      });
      const base = init(ctx);
      return () => {
        off();
        (base as (() => void) | void)?.();
      };
    };
    const p = (await testStructPlugin({ features: [own] })) as StructPluginInternals;
    const group = p.commands.group('G', async ({ run }) => {
      await run('test.add', { label: 'a' });
    });
    await running;
    expect(signal!.aborted).toBe(false);
    await p.dispose();
    expect(signal!.aborted).toBe(true);
    await group.catch(() => undefined);
  });
});
