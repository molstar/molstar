/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import { ReactiveConfig } from '@molstar/core/reactive';
import { StateTransformer } from '@molstar/core/state';
import { Task } from '@molstar/core/task';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { PluginStateObject as SO } from '@molstar/engine/state/objects';
import { addGroups, groupLabels, testFeature } from '../../_test/fixture.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import type { StructPluginInternals } from '../../plugin.js';
import { testStructPlugin } from '../../testing.js';
import { innerScope } from '../run-scope.js';
import type { RunScope, StructOrigin } from '../types.js';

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

  describe('an inner run has no more than what it stands in (plugin › Commands › Runner, An inner run)', () => {
    type Asked = { origin?: StructOrigin; scope?: RunScope; signal?: AbortSignal };
    const seen: { origin?: string; scope?: RunScope; by?: string; within?: boolean }[] = [];
    let asked: Asked = {};
    /** Safe commands that make `test.inner`, an unsafe one, each in its way, with what `asked` says. */
    const composes: StructFeature = {
      id: 'composes',
      title: 'Composes',
      commands: (ctx: StructFeatureContext) => {
        type G = {
          run: Run;
          group: (l: string, f: (g: G) => Promise<Answer>, o?: object) => Promise<Answer>;
          signal: AbortSignal;
        };
        type Answer = { ok: boolean; message?: string };
        type Run = (id: string, args: object, o?: object) => Promise<Answer>;
        const { run, group } = ctx.commands as unknown as {
          run: Run;
          group: (l: string, f: (g: G) => Promise<Answer>, h: undefined, o: object) => Promise<Answer>;
        };
        const inner = 'test.inner';
        const ways: Record<string, (signal: AbortSignal) => Promise<Answer>> = {
          group: (signal) => group('In', (g) => g.run(inner, {}, asked), undefined, { signal }),
          'group-asks': (signal) => group('In', (g) => g.run(inner, {}), undefined, { signal, ...asked }),
          nested: (signal) => group('In', (g) => g.group('In', (n) => n.run(inner, {}), asked), undefined, { signal }),
          'by-signal': (signal) => run(inner, {}, { ...asked, signal }),
          'by-group-signal': (signal) =>
            group('In', (g) => run(inner, {}, { ...asked, signal: g.signal }), undefined, { signal }),
        };
        const made = (
          id: string,
          effect: string,
          work: (o: { signal: AbortSignal; origin?: string; scope?: RunScope }) => Promise<unknown>,
          safe = true,
        ) =>
          ({
            id,
            title: id,
            category: 'Test',
            effect,
            safe,
            queues: true,
            run: (_a: object, _c: unknown, _s: AbortSignal, o: never) => work(o),
          }) as never;
        return [
          ...Object.entries(ways).flatMap(([way, go]) =>
            ['commit', 'view'].map((effect) =>
              made(`test.${way}-${effect}`, effect, async ({ signal }) => {
                const r = await go(signal);
                if (!r.ok) throw new Error(r.message);
                return { changed: true };
              }),
            ),
          ),
          made(inner, 'read', async ({ origin, scope }) => (seen.push({ origin, scope }), { changed: false }), false),
        ];
      },
    } as StructFeature;
    const ways = ['group', 'group-asks', 'nested', 'by-signal', 'by-group-signal'];
    let p: StructPluginInternals;
    beforeAll(async () => {
      p = (await testStructPlugin({ features: [testFeature(), composes] })) as StructPluginInternals;
    });
    afterAll(() => p.dispose());
    const go = async (id: string, by: Asked, inner: Asked = {}) => {
      seen.length = 0;
      asked = inner;
      const r = await (
        p.commands.run as (id: string, a: object, o: object) => Promise<{ ok: boolean; message?: string }>
      )(id, {}, by);
      return { ok: r.ok, message: r.message, origin: seen[0]?.scope?.origin ?? seen[0]?.origin };
    };

    it.each(ways.flatMap((w) => [`test.${w}-commit`, `test.${w}-view`]))('%s', async (id) => {
      // who ran it is who its inner run is by, whatever it asks for beyond that
      for (const origin of ['host', 'person', 'url'] as const)
        expect(await go(id, { origin })).toMatchObject({ ok: true, origin });
      expect(await go(id, { origin: 'url' }, { origin: 'person' })).toMatchObject({ ok: true, origin: 'url' });
      expect(await go(id, { origin: 'url' }, { scope: { origin: 'host' } })).toMatchObject({ ok: true, origin: 'url' });
      // less is had by asking: an origin alone is its scope too
      expect(await go(id, { origin: 'person' }, { origin: 'url' })).toMatchObject({ ok: true, origin: 'url' });
      // a link's stays a link's: refused by the unsafe command's name, and so is one asked for as a link's
      const refused = { ok: false, origin: undefined, message: expect.stringContaining('`test.inner`') };
      expect(await go(id, { origin: 'link' })).toMatchObject(refused);
      expect(await go(id, { origin: 'link' }, { origin: 'person' })).toMatchObject(refused);
      expect(await go(id, { origin: 'link' }, { scope: { origin: 'file' } })).toMatchObject(refused);
      expect(await go(id, { origin: 'person' }, { origin: 'link' })).toMatchObject(refused);
    });

    it('a group of the host’s own bounds its runs the same', async () => {
      const inner = (group: object, run: object) =>
        p.commands.group(
          'G',
          (g) => (g.run as (id: string, a: object, o: object) => Promise<{ ok: boolean }>)('test.inner', {}, run),
          undefined,
          group,
        );
      seen.length = 0;
      expect(await inner({}, { origin: 'link' })).toMatchObject({ ok: false });
      expect(await inner({ origin: 'link' }, { origin: 'person' })).toMatchObject({ ok: false });
      expect(seen).toEqual([]);
      expect(await inner({ origin: 'url' }, { origin: 'person' })).toMatchObject({ ok: true });
      expect(seen[0].scope).toEqual({ origin: 'url' });
    });

    it('of the hosts a person allowed, only those it stands among', () => {
      const file = { origin: 'file', allowedHosts: new Set(['a', 'b']) } as RunScope;
      expect(innerScope({ origin: 'file', allowedHosts: new Set(['b', 'c']) } as RunScope, file)).toEqual({
        origin: 'file',
        allowedHosts: new Set(['b']),
      });
      expect(innerScope({ origin: 'file', allowedHosts: new Set(['c']) } as RunScope, { origin: 'url' })).toEqual({
        origin: 'file',
        allowedHosts: new Set(),
      });
      expect(innerScope({ origin: 'file' }, file)).toBe(file);
      expect(innerScope({ origin: 'person' }, { origin: 'host', depth: 2 })).toEqual({ origin: 'person', depth: 2 });
    });

    it('who is told: a press by its mark, a page’s run by none, what a run makes as part of it', async () => {
      const told: (string | boolean | undefined)[][] = [];
      const sub = p.events.command.subscribe((e) => void told.push([e.id, e.by, e.within !== undefined]));
      await go('test.group-commit', { origin: 'person' });
      await go('test.group-commit', {});
      await go('test.group-commit', { origin: 'url', pressed: true } as Asked);
      sub.unsubscribe();
      const by = (b?: string) => [
        ['test.inner', b, true],
        ['test.group-commit', b, false],
      ];
      expect(told).toEqual([...by('press'), ...by(), ...by('press')]);
    });
  });

  it('a lane run asked for inside one with its own `signal` argument is refused with words, not queued behind it', async () => {
    let inner: Promise<{ ok: boolean; message?: string }> | undefined;
    const maker: StructFeature = {
      id: 'maker',
      title: 'Maker',
      commands: (ctx: StructFeatureContext) => [
        {
          id: 'maker.go',
          title: 'Go',
          category: 'Test',
          effect: 'commit',
          run: async (_a: object, _c: unknown, signal: AbortSignal) => {
            inner = ctx.commands.run('test.add', { label: 'x' }, { signal });
            const r = await inner;
            if (!r.ok) throw new Error(r.message);
            return { changed: true };
          },
        } as never,
      ],
    };
    const p = await testStructPlugin({ features: [testFeature(), maker] });
    const r = await (p.commands.run as (id: string) => Promise<{ ok: boolean; message?: string }>)('maker.go');
    expect(r).toMatchObject({ ok: false, message: expect.stringContaining('cannot run inside') });
    await p.dispose();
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

  it.each([
    ['the default', {}],
    ['many', { limit: 4321 }],
    ['bytes that are no number', { maxCheckpointBytes: Number.NaN }],
  ])('a plugin made with a `config.history` settles: %s', async (_, history) => {
    const errors: string[] = [];
    const before = ReactiveConfig.onUnhandledError;
    ReactiveConfig.onUnhandledError = (e) => errors.push(String(e));
    try {
      const p = await testStructPlugin({ features: [testFeature()], config: { history } });
      expect((await p.commands.run('test.bump', { by: 1 })).ok).toBe(true);
      expect((await p.commands.run('history.undo')).ok).toBe(true);
      await p.dispose();
    } finally {
      ReactiveConfig.onUnhandledError = before;
    }
    expect(errors).toEqual([]);
  });

  it('EC-131: `config.history.limit` is what is kept, past a hundred too; 0 is no undo, and a failed run is still taken back', async () => {
    const make = async (limit: number) => {
      const own = testFeature();
      const p = await testStructPlugin({ features: [own], config: { history: { limit } } });
      return { p: p as StructPluginInternals, own };
    };
    const { p: many } = await make(120);
    for (let i = 0; i < 122; i++) await many.commands.run('test.bump', { by: 1 });
    const steps = many.models.history.steps.value;
    expect([steps.length, steps.filter((s) => !s.unsafe).length]).toEqual([120, 120]);
    await many.dispose();

    const { p: none } = await make(0);
    expect((await none.commands.run('test.add', { label: 'a' })).ok).toBe(true);
    const before = none.host.engine.state.data.cells.size;
    expect(none.models.history.steps.value).toEqual([]);
    expect(await none.commands.run('history.undo')).toMatchObject({ ok: false, code: 'blocked' });
    expect((await none.commands.run('test.fail', {})).ok).toBe(false);
    expect(none.host.engine.state.data.cells.size).toBe(before);
    expect(none.log.entries.value.filter((e) => e.code === 'struct.history.checkpoints-dropped')).toEqual([]);
    await none.dispose();
  });

  it.each([Number.NaN, -1, 1.5, Number.POSITIVE_INFINITY, '10' as never])(
    'a `config.history.limit` of %s is refused by its name',
    async (limit) => {
      await expect(testStructPlugin({ config: { history: { limit } } })).rejects.toMatchObject({
        code: 'struct.compose.invalid-config',
        message: expect.stringContaining('config.history.limit'),
      });
    },
  );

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

describe('a cell that failed is its own run’s (plugin › Reporting › Errors)', () => {
  const Number = StateTransformer.create<SO.Root, SO.Data.String, { value: number }>('runner-test', {
    name: 'number',
    from: [SO.Root],
    to: [SO.Data.String],
    display: { name: 'Number' },
    params: () => ({ value: PD.Numeric(0) }),
    apply: ({ params }) =>
      Task.create('Number', async (ctx) => {
        await ctx.update('Making');
        if (params.value === 9) p.host.engine.managers.task.requestAbortAll('stop');
        await ctx.update('Made');
        if (params.value < 0) throw new Error(`no ${params.value}`);
        return new SO.Data.String(`${params.value}`, { label: `Number ${params.value}` });
      }),
  });
  const set = (ref: string, value: number) => {
    const { data } = p.host.engine.state;
    const b = data.build();
    if (data.cells.has(ref)) b.to(ref).update(Number, () => ({ value }));
    else b.toRoot<SO.Root>().apply(Number, { value }, { ref });
    return p.host.engine.runTask(data.updateTree(b));
  };
  const valueOf = (ref: string) => p.host.engine.state.data.cells.get(ref)?.obj?.data;
  const command = (id: string, effect: string, work: () => Promise<unknown>) => ({
    id,
    title: id,
    category: 'Test',
    effect,
    ...(effect === 'view' ? { replacesData: true } : {}),
    run: async () => (await work(), { changed: true }),
  });
  let broke!: () => void;
  let isBroken: Promise<void>;
  let go!: () => void;
  let held: Promise<void>;
  const cells = {
    id: 'cells',
    title: 'Cells',
    commands: () => [
      command('cells.break-and-wait', 'commit', async () => {
        await set('a', -1);
        broke();
        await held;
      }),
      command('cells.step', 'view', () => set('b', 2)),
      command('cells.mend', 'commit', async () => {
        await set('a', -1);
        await p.host.engine.dataTransaction(async () => void (await set('b', 2)));
        await set('a', 7);
      }),
      command('cells.stopped', 'commit', () => set('a', 9)),
    ],
  } as unknown as StructFeature;
  const run = (id: string) => (p.commands.run as (id: string) => Promise<{ ok: boolean; message?: string }>)(id);
  let p: StructPluginInternals;
  beforeEach(async () => {
    vi.spyOn(console, 'error').mockImplementation(() => {});
    p = (await testStructPlugin({ features: [testFeature(), cells] })) as StructPluginInternals;
    await set('a', 1);
    isBroken = new Promise((r) => {
      broke = r;
    });
    held = new Promise((r) => {
      go = r;
    });
  });
  afterEach(() => p.dispose());

  it('a step beside a run that broke one is not failed for it', async () => {
    const lane = run('cells.break-and-wait');
    await isBroken;
    const step = await run('cells.step');
    go();
    expect(step).toMatchObject({ ok: true });
    expect(await lane).toMatchObject({ ok: false, message: expect.stringContaining('no -1') });
    expect(valueOf('a')).toBe('1');
  });

  it('a run that mended it after a transaction of the engine’s is kept', async () => {
    expect(await run('cells.mend')).toMatchObject({ ok: true });
    expect([valueOf('a'), valueOf('b')]).toEqual(['7', '2']);
  });

  it('a run whose engine task was stopped leaves it as it was', async () => {
    expect(await run('cells.stopped')).toMatchObject({ ok: false });
    expect([p.host.engine.state.data.cells.get('a')!.status, valueOf('a')]).toEqual(['ok', '1']);
  });
});
