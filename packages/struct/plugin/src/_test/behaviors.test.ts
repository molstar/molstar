/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ReadonlyState } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { afterEach, describe, expect, it } from 'vitest';
import { mergeParams } from '../behaviors/registry.js';
import type { CommandRunEvent, HistoryEvent, StructBehavior } from '../behaviors/types.js';
import type { StructModels } from '../commands/types.js';
import type { StructPlugin, StructPluginInternals } from '../plugin.js';
import { MemoryStorageArea, memoryStorage } from '../persistence/storage.js';
import type { StructExtension, StructOverrides } from '../spec.js';
import { storesOf } from '../features/settings/index.js';
import { testStructPlugin } from '../testing.js';
import { behavior, type Probe, probeFeature } from './behaviors-fixture.js';
import { testFeature } from './fixture.js';

// The behavior registry (plugin › Behaviors): delivery, origin, depth, groups, failures, layers, the composed list.
// Each edge case EC-382…391 is a test named by it.

const probeOf = (p: StructPlugin, id = 'probe') => (p.models as unknown as Record<string, Probe>)[id];
const probeState = (m: StructModels) => (m as unknown as { probe: Probe }).probe.value as ReadonlyState<number>;
const info = (p: StructPlugin, id: string) => p.behaviors.list().find((b) => b.id === id);
/** The behaviors a test composed or registered (the built features' left out). */
// the built features' own behaviors are not what these tests register
const listed = (p: StructPlugin) =>
  p.behaviors.list().filter((b) => !['core', 'scene', 'canvas', 'camera', 'snapshots'].includes(b.owner));
const issues = (p: StructPlugin, code: string) => p.issues.value.filter((i) => i.code === code);

let plugins: StructPlugin[] = [];
async function make(...args: Parameters<typeof testStructPlugin>) {
  const p = await testStructPlugin(...args);
  plugins.push(p);
  return p;
}
afterEach(async () => {
  for (const p of plugins) await p.dispose();
  plugins = [];
});

/** Notes every run of `id` it hears (the `command` event), as `<tag>`. */
const noteOn = (id: string, tag: string, command = 'test.add') =>
  behavior(id, [{ event: 'command' }], (ctx) =>
    ctx.event('command', (e) => {
      if (e.id === command) void ctx.run('probe.note', { tag });
    }),
  );

describe('delivery', () => {
  it('EC-383: behaviors on one trigger run in registration order, then the host’s listeners', async () => {
    const heard: string[] = [];
    const first = behavior('probe.behavior.first', [{ event: 'command' }], (ctx) =>
      ctx.event('command', (e) => e.id === 'test.add' && heard.push('first')),
    );
    const second = behavior('probe.behavior.second', [{ event: 'command' }], (ctx) =>
      ctx.event('command', (e) => e.id === 'test.add' && heard.push('second')),
    );
    const p = (await make({ features: [testFeature(), probeFeature([first, second])] })) as StructPluginInternals;
    p.registry.listen('command', (e) => (e as CommandRunEvent).id === 'test.add' && heard.push('host'));
    await p.commands.run('test.add', { label: 'a' });
    expect(heard).toEqual(['first', 'second', 'host']);
    // a host's listener that throws is said; the others still hear
    p.registry.listen('command', () => {
      throw new Error('listener broke');
    });
    p.registry.listen('command', (e) => (e as CommandRunEvent).id === 'test.add' && heard.push('after'));
    await p.commands.run('test.add', { label: 'b' });
    expect(heard.slice(3)).toEqual(['first', 'second', 'host', 'after']);
    expect(p.issues.value.at(-1)).toMatchObject({ code: 'struct.behavior.listener-threw' });
    expect(listed(p).map((b) => [b.id, b.owner, b.state])).toEqual([
      ['probe.behavior.first', 'probe', 'on'],
      ['probe.behavior.second', 'probe', 'on'],
    ]);
  });

  it('a run’s end and its step are occurrences: `command` with its outcome, `history` committed, undone, redone', async () => {
    const seen: string[] = [];
    const watch = behavior('probe.behavior.watch', [{ event: 'command' }, { event: 'history' }], (ctx) => {
      ctx.event('command', (e) => seen.push(`${e.id}:${e.result.ok ? 'ok' : e.result.code}:${e.origin}`));
      ctx.event('history', (e: HistoryEvent) => seen.push(`${e.kind} ${e.label}`));
    });
    const p = await make({ features: [testFeature(), probeFeature([watch])] });
    await p.commands.run('test.add', { label: 'a' });
    await p.commands.run('test.fail', { label: 'b' }, { origin: 'script' });
    await p.commands.run('history.undo');
    await p.commands.run('history.redo');
    expect(seen).toEqual([
      'committed Add a group',
      'test.add:ok:person',
      'test.fail:failed:script',
      'undone Add a group',
      'history.undo:ok:person',
      'redone Add a group',
      'history.redo:ok:person',
    ]);
  });

  it('EC-385: a state trigger runs at register with its value; an event trigger waits for the next occurrence', async () => {
    const values: number[] = [];
    const events: string[] = [];
    const onState = behavior('probe.behavior.state', [{ state: 'probe' as never }], (ctx) =>
      ctx.state('probe' as never, probeState, (v) => values.push(v)),
    );
    const onEvent = behavior('probe.behavior.event', [{ event: 'command' }], (ctx) =>
      ctx.event('command', (e) => events.push(e.id)),
    );
    const p = await make({
      features: [probeFeature([onState, onEvent])],
      overrides: { 'probe.behavior.state': { enabled: false } } as StructOverrides,
    });
    probeOf(p).value.set(3);
    expect(values).toEqual([]);
    await p.behaviors.setEnabled('probe.behavior.state' as never, true);
    expect(values).toEqual([3]);
    await p.commands.run('probe.set', { value: 4 });
    expect(values).toEqual([3, 4]);
    expect(events).toEqual(['behavior.set-enabled', 'probe.set']);
  });

  it('a state’s origin is the run that changed it, `host` outside any run (a link cannot run as the host)', async () => {
    const follow = behavior('probe.behavior.follow', [{ state: 'probe' as never }], (ctx) =>
      ctx.state('probe' as never, probeState, (v) => v && void ctx.run('probe.note', { tag: `v${v}` })),
    );
    const p = await make({ features: [probeFeature([follow])] });
    await p.commands.run('probe.set', { value: 1 }, { origin: 'link' });
    probeOf(p).value.set(2);
    await p.settle();
    expect(probeOf(p).notes).toEqual([
      { tag: 'v1', origin: 'link', depth: 1 },
      { tag: 'v2', origin: 'host', depth: 1 },
    ]);
  });

  it('`models.settings.uiTheme` is `light` headless; the viewer’s write is a change outside any run (B-6)', async () => {
    const themes: string[] = [];
    const follow = behavior('probe.behavior.theme', [{ state: 'settings' }], (ctx) =>
      ctx.state(
        'settings',
        (m) => m.settings.uiTheme,
        (t) => themes.push(t),
      ),
    );
    const p = await make({ features: [probeFeature([follow])] });
    p.models.settings.setUiTheme('dark');
    expect(themes).toEqual(['light', 'dark']);
  });

  it('EC-391: a group’s occurrences reach the behaviors when it commits, in order, with its origin; none on rollback', async () => {
    const heard: string[] = [];
    const watch = behavior('probe.behavior.watch', [{ event: 'command' }, { state: 'probe' as never }], (ctx) => {
      ctx.event('command', (e) => e.id.startsWith('test.') && heard.push(`b:${e.id}:${e.origin}`));
      ctx.state('probe' as never, probeState, (v) => v && heard.push(`b:state ${v}`));
    });
    const p = (await make({ features: [testFeature(), probeFeature([watch])] })) as StructPluginInternals;
    p.registry.listen('command', (e) => {
      const { id } = e as CommandRunEvent;
      if (id.startsWith('test.')) heard.push(`host:${id}`);
    });
    await p.commands.group(
      'Two',
      async (g) => {
        await g.run('test.add', { label: 'a' });
        await g.run('probe.set', { value: 5 });
        await g.run('test.bump', { by: 1 });
        heard.push('group ends');
      },
      undefined,
      { origin: 'script' },
    );
    expect(heard).toEqual([
      'host:test.add',
      'host:test.bump',
      'group ends',
      'b:test.add:script',
      'b:test.bump:script',
      'b:state 5',
    ]);
    heard.length = 0;
    await p.commands.group('Fails', async (g) => {
      await g.run('test.add', { label: 'b' });
      await g.run('probe.set', { value: 6 });
      await g.run('test.fail', { label: 'c' });
    });
    // the state change is dropped with the rest
    expect(heard).toEqual(['host:test.add', 'host:test.fail']);
  });

  it('a handler’s later run takes the narrowest trigger it was given: a link’s await outlives a gesture', async () => {
    let open!: () => void;
    const gate = new Promise<void>((r) => {
      open = r;
    });
    let later: Promise<unknown> | undefined;
    const b = behavior('probe.behavior.later', [{ state: 'probe' as never }, { gesture: '*' }], (ctx) => {
      ctx.state('probe' as never, probeState, (v) => {
        if (v === 1) later = gate.then(() => ctx.run('probe.note', { tag: 'later' }));
      });
      ctx.gesture('*', () => {
        void ctx.run('probe.note', { tag: 'gesture' });
        return 'probe.note';
      });
    });
    const p = (await make({ features: [probeFeature([b])] })) as StructPluginInternals;
    await p.commands.run('probe.set', { value: 1 }, { origin: 'link' });
    const modifiers = { shift: false, alt: false, control: false, meta: false };
    p.registry.gesture({ surface: 'canvas', gesture: 'click', modifiers, button: 0 });
    open();
    await later;
    await p.settle();
    expect(probeOf(p).notes).toEqual([
      { tag: 'gesture', origin: 'person', depth: 1 },
      { tag: 'later', origin: 'link', depth: 1 },
    ]);
  });

  it('a run or a group says what made it: a gesture the press, after an await while given nothing else; a page’s run a behavior', async () => {
    const later: Promise<unknown>[] = [];
    const answer = (ctx: Parameters<Parameters<typeof behavior>[2]>[0]) => {
      void ctx.run('probe.note', { tag: 'run' });
      later.push(
        ctx.group('G', (g) => g.run('probe.note', { tag: 'group' })),
        Promise.resolve().then(() => ctx.run('probe.note', { tag: 'later' })),
      );
    };
    const b = behavior('probe.behavior.said', [{ state: 'probe' as never }, { gesture: '*' }], (ctx) => {
      ctx.state('probe' as never, probeState, (v) => v && answer(ctx));
      ctx.gesture('*', () => (answer(ctx), 'probe.note'));
    });
    const p = (await make({ features: [probeFeature([b])] })) as StructPluginInternals;
    const by: string[] = [];
    p.events.command.subscribe((e) => {
      if (e.id === 'probe.note') by.push(`${(e.args as { tag: string }).tag}: ${e.by}`);
    });
    const said = async () => {
      await Promise.all(later.splice(0));
      return by.splice(0).sort();
    };
    const modifiers = { shift: false, alt: false, control: false, meta: false };
    p.registry.gesture({ surface: 'canvas', gesture: 'click', modifiers, button: 0 });
    expect(await said()).toEqual(['group: press', 'later: press', 'run: press']);
    await p.commands.run('probe.set', { value: 1 });
    expect(await said()).toEqual(['group: behavior', 'later: behavior', 'run: behavior']);
    // whose late run it is, nothing says once it was given both: a click's is no press either
    p.registry.gesture({ surface: 'canvas', gesture: 'click', modifiers, button: 0 });
    expect(await said()).toEqual(['group: press', 'later: behavior', 'run: press']);
  });

  it('a group holds its own runs’ changes only: a beside link run’s go out at once, as the link, and stay on rollback', async () => {
    let ran: Promise<unknown> | undefined;
    const follow = behavior('probe.behavior.follow', [{ state: 'probe' as never }], (ctx) =>
      ctx.state('probe' as never, probeState, (v) => {
        if (v) ran = ctx.run('probe.note', { tag: `v${v}` });
      }),
    );
    const p = await make({ features: [testFeature(), probeFeature([follow])] });
    let started!: () => void;
    const inside = new Promise<void>((r) => {
      started = r;
    });
    let end!: () => void;
    const gate = new Promise<void>((r) => {
      end = r;
    });
    const group = p.commands.group('Long', async (g) => {
      await g.run('test.add', { label: 'a' });
      started();
      await gate;
      await g.run('test.fail', { label: 'b' });
    });
    await inside;
    await p.commands.run('probe.set', { value: 2 }, { origin: 'link' });
    await ran;
    expect(probeOf(p).notes).toEqual([{ tag: 'v2', origin: 'link', depth: 1 }]);
    end();
    expect((await group).ok).toBe(false);
    expect(probeOf(p).notes).toHaveLength(1);
  });

  it('a change in a narrowed read keeps its scope: a group’s open as a file triggers as `file`', async () => {
    const follow = behavior('probe.behavior.follow', [{ state: 'probe' as never }], (ctx) =>
      ctx.state('probe' as never, probeState, (v) => v && void ctx.run('probe.note', { tag: `v${v}` })),
    );
    const p = await make({ features: [probeFeature([follow])] });
    await p.commands.group('Open', (g) => g.run('probe.narrowed', { value: 3 }));
    await p.settle();
    expect(probeOf(p).notes).toEqual([{ tag: 'v3', origin: 'file', depth: 1 }]);
  });
});

describe('failures and bounds', () => {
  it('EC-382: a behavior that throws is unregistered and listed `failed`; the others run; on again registers it', async () => {
    let calls = 0;
    const bad = behavior('probe.behavior.bad', [{ event: 'command' }], (ctx) =>
      ctx.event('command', (e) => {
        if (e.id !== 'test.add') return;
        calls++;
        throw new Error('broken');
      }),
    );
    const p = await make({ features: [testFeature(), probeFeature([bad, noteOn('probe.behavior.good', 'good')])] });
    await p.commands.run('test.add', { label: 'a' });
    await p.settle();
    await p.commands.run('test.add', { label: 'b' });
    await p.settle();
    expect(calls).toBe(1);
    expect(probeOf(p).notes.map((n) => n.tag)).toEqual(['good', 'good']);
    expect(info(p, 'probe.behavior.bad')).toMatchObject({ state: 'failed', issue: { code: 'struct.behavior.threw' } });
    expect(issues(p, 'struct.behavior.threw')[0].message).toBe('"probe.behavior.bad" stopped: broken');
    await p.behaviors.setEnabled('probe.behavior.bad' as never, true);
    expect(info(p, 'probe.behavior.bad')?.state).toBe('on');

    const inRegister: StructBehavior = {
      ...bad,
      id: 'probe.behavior.register',
      register: () => {
        throw new Error('no');
      },
    };
    expect((await p.behaviors.register(inRegister)).ok).toBe(true);
    expect(info(p, 'probe.behavior.register')?.state).toBe('failed');
    const inUpdate: StructBehavior<{ n: number }> = {
      ...behavior('probe.behavior.update', [], () => {}),
      params: { n: PD.Numeric(1) },
      register: () => ({
        update: () => {
          throw new Error('no update');
        },
        unregister: () => {},
      }),
    };
    await p.behaviors.register(inUpdate);
    await p.behaviors.update('probe.behavior.update' as never, { n: 2 } as never);
    expect(info(p, 'probe.behavior.update')?.state).toBe('failed');
  });

  it('EC-384: a refused or failed effect is logged as any run’s, kept as `last`; no retry; the behavior stays on', async () => {
    const refused = behavior('probe.behavior.refused', [{ event: 'command' }], (ctx) =>
      ctx.event('command', (e) => e.id === 'test.add' && void ctx.run('test.needy')),
    );
    const p = await make({ features: [testFeature(), probeFeature([refused])] });
    await p.commands.run('test.add', { label: 'a' });
    await p.settle();
    expect(info(p, 'probe.behavior.refused')).toMatchObject({
      state: 'on',
      last: { command: 'test.needy', outcome: { ok: false, code: 'blocked' } },
    });
  });

  it('EC-386: switched off during its effect, its run is aborted and nothing calls it after', async () => {
    const test = testFeature();
    let heard = 0;
    const slow = behavior('probe.behavior.slow', [{ event: 'command' }], (ctx) =>
      ctx.event('command', (e) => {
        heard++;
        if (e.id === 'test.add') void ctx.run('test.slow', { label: 'slow' });
      }),
    );
    const p = await make({ features: [test, probeFeature([slow])] });
    const started = test.slowStarted();
    await p.commands.run('test.add', { label: 'a' });
    await started;
    await p.behaviors.setEnabled('probe.behavior.slow' as never, false);
    await p.settle();
    expect(info(p, 'probe.behavior.slow')).toMatchObject({
      state: 'off',
      last: { command: 'test.slow', outcome: { ok: false, code: 'aborted' } },
    });
    const before = heard;
    await p.commands.run('test.add', { label: 'b' });
    expect(heard).toBe(before);
  });

  it('EC-387: a chain of behaviors stops `config.behaviors.maxDepth` runs deep, with one issue naming them', async () => {
    const echo = behavior('probe.behavior.echo', [{ event: 'command' }], (ctx) =>
      ctx.event('command', (e) => e.id === 'probe.note' && void ctx.run('probe.note', { tag: 'echo' })),
    );
    const p = await make({ features: [probeFeature([echo])], config: { behaviors: { maxDepth: 3 } } });
    await p.commands.run('probe.note', { tag: 'start' });
    await p.settle();
    expect(probeOf(p).notes.map((n) => n.depth)).toEqual([0, 1, 2, 3]);
    expect(p.issues.value.at(-1)).toMatchObject({ code: 'struct.behavior.depth' });
    expect(issues(p, 'struct.behavior.depth').map((i) => i.message)).toEqual([
      'Behaviors stopped 3 runs deep from one occurrence: probe.behavior.echo',
    ]);
  });

  it('EC-387 through a state and through a group: the depth travels in the scope of each', async () => {
    const step = behavior('probe.behavior.step', [{ state: 'probe' as never }], (ctx) =>
      ctx.state('probe' as never, probeState, (v) => v && void ctx.run('probe.set', { value: v + 1 })),
    );
    const p = await make({ features: [probeFeature([step])], config: { behaviors: { maxDepth: 3 } } });
    await p.commands.run('probe.set', { value: 1 });
    await p.settle();
    expect(probeOf(p).value.value).toBe(4);
    expect(issues(p, 'struct.behavior.depth')).toHaveLength(1);

    const grouped = behavior('probe.behavior.grouped', [{ event: 'command' }], (ctx) =>
      ctx.event(
        'command',
        (e) => e.id === 'probe.note' && void ctx.group('Again', (g) => g.run('probe.note', { tag: 'again' })),
      ),
    );
    const q = await make({ features: [probeFeature([grouped])], config: { behaviors: { maxDepth: 3 } } });
    await q.commands.run('probe.note', { tag: 'start' });
    await q.settle();
    expect(probeOf(q).notes.map((n) => n.depth)).toEqual([0, 1, 2, 3]);
    expect(issues(q, 'struct.behavior.depth')).toHaveLength(1);
  });

  it('two state behaviors ping-ponging beside a long lane run stop at the bound (a tie of scopes takes the deeper)', async () => {
    const runs: Promise<unknown>[] = [];
    const ping = (id: string, odd: boolean) =>
      behavior(id, [{ state: 'probe' as never }], (ctx) =>
        ctx.state('probe' as never, probeState, (v) => {
          if (v && v % 2 === (odd ? 1 : 0)) runs.push(ctx.run('probe.set', { value: v + 1 }));
        }),
      );
    const p = await make({
      features: [probeFeature([ping('probe.behavior.ping', true), ping('probe.behavior.pong', false)])],
      config: { behaviors: { maxDepth: 4 } },
    });
    const long = p.commands.run('probe.wait');
    await p.commands.run('probe.set', { value: 1 });
    for (let i = 0; i < runs.length; i++) await runs[i];
    expect(probeOf(p).value.value).toBe(5);
    expect(issues(p, 'struct.behavior.depth')).toHaveLength(1);
    probeOf(p).open?.();
    await long;
  });

  it('EC-389: a trigger it did not declare fails it with `struct.behavior.undeclared-trigger`', async () => {
    const sly = behavior('probe.behavior.sly', [{ event: 'history' }], (ctx) => ctx.event('command', () => {}));
    const p = await make({ features: [probeFeature([sly])] });
    expect(info(p, 'probe.behavior.sly')).toMatchObject({
      state: 'failed',
      issue: { code: 'struct.behavior.undeclared-trigger' },
    });
  });

  it('EC-388: an unknown or duplicate id, params its params refuse, a kept value that no longer fits', async () => {
    const when = behavior<{ when: 'first' | 'every' }>('probe.behavior.when', [], () => {}, {
      params: { when: PD.Select<'first' | 'every'>('first', PD.arrayToOptions(['first', 'every'] as const)) },
    });
    await expect(
      make({ features: [probeFeature()], overrides: { 'probe.behavior.missing': null } as StructOverrides }),
    ).rejects.toMatchObject({ code: 'struct.compose.unknown-override' });
    await expect(make({ features: [probeFeature([when]), probeFeature([when], 'other')] })).rejects.toMatchObject({
      code: 'struct.compose.duplicate-id',
      data: { owners: ['probe', 'other'] },
    });
    await expect(
      make({
        features: [probeFeature([when])],
        overrides: { 'probe.behavior.when': { params: { when: 'never' } } } as StructOverrides,
      }),
    ).rejects.toMatchObject({ code: 'struct.compose.invalid-options', data: { field: 'params.when' } });

    const p = await make({ features: [probeFeature([when])] });
    const twice = await p.behaviors.register(when);
    expect(twice).toMatchObject({ ok: false, code: 'invalid', detail: { code: 'struct.behavior.duplicate-id' } });
    const bad = await p.behaviors.update('probe.behavior.when' as never, { when: 'never' } as never);
    expect(bad).toMatchObject({
      ok: false,
      code: 'invalid',
      field: 'params.when',
      detail: { code: 'struct.behavior.invalid' },
    });
    expect(info(p, 'probe.behavior.when')?.params).toEqual({ when: 'first' });
    const none = await p.commands.run('behavior.set-enabled', { id: 'probe.behavior.none', on: true });
    expect(none).toMatchObject({ ok: false, code: 'invalid', detail: { code: 'struct.behavior.unknown' } });

    // kept by a plugin without it (one with it would drop it at once), read by one with it
    const area = new MemoryStorageArea();
    const a = await testStructPlugin({ features: [probeFeature()], storage: memoryStorage({ area }) });
    await a.commands.run('settings.set', {
      area: 'behaviors',
      values: { 'probe.behavior.when': { params: { when: 'never' } } },
    });
    await a.dispose();
    const b = await make({ features: [probeFeature([when])], storage: memoryStorage({ area }) });
    expect(issues(b, 'struct.settings.dropped')).toHaveLength(1);
    expect(info(b, 'probe.behavior.when')?.params).toEqual({ when: 'first' });
  });
});

describe('gestures and keys', () => {
  it('EC-383: a gesture both take runs both, the conflict said once; a key goes to the first taker in the nearest scope', async () => {
    const click = (id: string, pattern: string) =>
      behavior(id, [{ gesture: pattern }], (ctx) =>
        ctx.gesture(pattern, (g) => (g.gesture === 'click' ? `${id}.command` : undefined)),
      );
    const key = (id: string, scope: string) =>
      behavior(id, [{ key: scope }], (ctx) => ctx.key(scope, (k) => (k.key === 'f' ? `${id}.command` : undefined)));
    const p = (await make({
      features: [
        probeFeature([
          click('probe.behavior.a', '*.click'),
          click('probe.behavior.b', 'canvas.click'),
          key('probe.behavior.global', 'global'),
          key('probe.behavior.canvas', 'canvas'),
        ]),
      ],
    })) as StructPluginInternals;
    const modifiers = { shift: false, alt: false, control: false, meta: false };
    // Alt: a gesture the pointer bindings leave alone (a click on nothing resets the camera)
    const g = { surface: 'canvas', gesture: 'click', modifiers: { ...modifiers, alt: true }, button: 0 } as const;
    expect(p.registry.gesture(g)).toEqual(['probe.behavior.a.command', 'probe.behavior.b.command']);
    expect(p.registry.gesture(g)).toHaveLength(2);
    expect(p.registry.gesture({ ...g, surface: 'sequence' })).toEqual(['probe.behavior.a.command']);
    expect(issues(p, 'struct.behavior.conflict')).toMatchObject([{ code: 'struct.behavior.conflict' }]);

    expect(p.registry.key({ key: 'f', modifiers, scope: 'canvas' })).toBe('probe.behavior.canvas.command');
    expect(p.registry.key({ key: 'f', modifiers, scope: 'panel:scene' })).toBe('probe.behavior.global.command');
    p.registry.key({ key: 'f', modifiers, scope: 'canvas' });
    expect(p.issues.value.at(-1)).toMatchObject({ code: 'struct.behavior.shadowed' });
    expect(issues(p, 'struct.behavior.shadowed').map((i) => i.message)).toEqual([
      '"probe.behavior.global" does not get f: "probe.behavior.canvas" takes it first',
    ]);
  });
});

describe('params by entry', () => {
  it('a table merges by entry: null kept (none), undefined removes the entry (the layer below shows)', () => {
    const layer = mergeParams({ table: { a: 'x', b: 'y' } }, { table: { a: null, b: undefined, c: 'z' } });
    expect(layer).toEqual({ table: { a: null, c: 'z' } });
    expect(Object.hasOwn((layer as { table: object }).table, 'b')).toBe(false);
    expect(mergeParams({}, { table: { a: undefined } })).toEqual({ table: {} });
  });
});

describe('layers and composition', () => {
  const tunable = (calls: object[] = []) =>
    ({
      id: 'probe.behavior.tunable',
      label: 'Tunable',
      params: { when: PD.Text('first'), table: PD.Value<Record<string, string | null>>({ a: 'x', b: 'y' }) },
      triggers: [],
      register: (_ctx, params) => {
        calls.push(params);
        return { update: (p) => calls.push(p), unregister: () => {} };
      },
    }) as StructBehavior<{ when: string; table: Record<string, string | null> }>;

  it('overrides: `null` removes, a behavior replaces in place, a patch merges (a table by entry, `null` kept)', async () => {
    const replacement = { ...noteOn('probe.behavior.second', 'x'), label: 'Replaced' };
    const p = await make({
      features: [probeFeature([noteOn('probe.behavior.first', 'f'), noteOn('probe.behavior.second', 's'), tunable()])],
      overrides: {
        'probe.behavior.first': null,
        'probe.behavior.second': replacement,
        'probe.behavior.tunable': { enabled: false, params: { table: { b: null, c: 'z' } } },
      } as StructOverrides,
    });
    expect(listed(p).map((b) => [b.id, b.label, b.state])).toEqual([
      ['probe.behavior.second', 'Replaced', 'on'],
      ['probe.behavior.tunable', 'Tunable', 'off'],
    ]);
    expect(info(p, 'probe.behavior.tunable')?.defaults).toEqual({
      enabled: false,
      params: { when: 'first', table: { a: 'x', b: null, c: 'z' } },
    });
    // a replacement keeps the id and the params: another id or other params fail creation
    const other = { ...noteOn('probe.behavior.other', 'x') };
    await expect(
      make({
        features: [probeFeature([noteOn('probe.behavior.second', 's')])],
        overrides: { 'probe.behavior.second': other } as StructOverrides,
      }),
    ).rejects.toMatchObject({ code: 'struct.compose.invalid-options', data: { id: 'probe.behavior.second' } });
    await expect(
      make({
        features: [probeFeature([tunable()])],
        overrides: { 'probe.behavior.tunable': { ...tunable(), params: { when: PD.Text('') } } } as StructOverrides,
      }),
    ).rejects.toMatchObject({ code: 'struct.compose.invalid-options' });
  });

  it('three layers: the host’s held for the run, the person’s kept under `behaviors.<id>`; `reset` forgets the person’s', async () => {
    const area = new MemoryStorageArea();
    const calls: object[] = [];
    const options = () => ({ features: [probeFeature([tunable(calls)])], storage: memoryStorage({ area }) });
    const a = await testStructPlugin(options());
    await a.behaviors.update('probe.behavior.tunable' as never, { when: 'host' } as never);
    await a.commands.run('behavior.update', { id: 'probe.behavior.tunable', params: { table: { a: 'person' } } });
    expect(calls.at(-1)).toEqual({ when: 'host', table: { a: 'person', b: 'y' } });
    expect(a.models.settings.get('behaviors')).toEqual({
      'probe.behavior.tunable': { params: { table: { a: 'person' } } },
    });
    await a.dispose();

    const b = await make(options());
    expect(calls.at(-1)).toEqual({ when: 'first', table: { a: 'person', b: 'y' } });
    await b.behaviors.update('probe.behavior.tunable' as never, { when: 'host' } as never);
    await b.behaviors.reset('probe.behavior.tunable' as never);
    expect(info(b, 'probe.behavior.tunable')?.params).toEqual({ when: 'host', table: { a: 'x', b: 'y' } });
    expect(b.models.settings.get('behaviors')).toEqual({ 'probe.behavior.tunable': undefined });
  });

  it("a run given a scope only (a host's) sets the host's layer, never the person's kept one", async () => {
    const a = await testStructPlugin({ features: [probeFeature([tunable()])] });
    try {
      const id = 'probe.behavior.tunable';
      await a.commands.run('behavior.update', { id, params: { table: { a: 'host' } } }, { scope: { origin: 'host' } });
      expect(info(a, id)?.params).toMatchObject({ table: { a: 'host' } });
      expect((a.models.settings.get('behaviors') as Record<string, unknown>)[id]).toBeUndefined();
    } finally {
      await a.dispose();
    }
  });

  it('off is not gone: listed with its params, an update while off stored; `unregister` removes it', async () => {
    const calls: object[] = [];
    const p = await make({ features: [probeFeature([tunable(calls)])] });
    await p.behaviors.setEnabled('probe.behavior.tunable' as never, false);
    expect(p.behaviors.enabled('probe.behavior.tunable' as never)).toBe(false);
    await p.behaviors.update('probe.behavior.tunable' as never, { when: 'later' } as never);
    expect(calls).toHaveLength(1);
    expect(info(p, 'probe.behavior.tunable')).toMatchObject({ state: 'off', params: { when: 'later' } });
    await p.behaviors.setEnabled('probe.behavior.tunable' as never, true);
    expect(calls.at(-1)).toMatchObject({ when: 'later' });
    await p.behaviors.unregister('probe.behavior.tunable' as never);
    expect(info(p, 'probe.behavior.tunable')).toBeUndefined();
    expect(listed(p)).toEqual([]);
  });

  it('a host’s behavior at run time is owned by `host`, after the composed ones; an extension’s by the extension', async () => {
    const ext: StructExtension = {
      id: 'my-ext',
      title: 'Mine',
      init(ctx) {
        void ctx.behaviors.register(noteOn('my-ext.behavior.note', 'ext'));
      },
    };
    const p = await make({
      features: [testFeature(), probeFeature([noteOn('probe.behavior.note', 'probe')])],
      extensions: [ext],
    });
    expect((await p.behaviors.register(noteOn('host.behavior.note', 'host'))).ok).toBe(true);
    expect(listed(p).map((b) => [b.id, b.owner])).toEqual([
      ['probe.behavior.note', 'probe'],
      ['my-ext.behavior.note', 'my-ext'],
      ['host.behavior.note', 'host'],
    ]);
    await p.commands.run('test.add', { label: 'a' });
    await p.settle();
    expect(probeOf(p).notes.map((n) => n.tag)).toEqual(['probe', 'ext', 'host']);
  });

  it('`behavior.register` is never safe: a link cannot register one', async () => {
    const p = await make({ features: [probeFeature()] });
    const r = await p.commands.run(
      'behavior.register',
      { behavior: noteOn('host.behavior.x', 'x') },
      { origin: 'link' },
    );
    expect(r.ok).toBe(false);
    expect(listed(p)).toEqual([]);
  });
});

describe('the built reactions as behaviors', () => {
  it('the minimal composition lists the built features’ behaviors, each with its default', async () => {
    const p = await make();
    expect(p.behaviors.list().map((b) => [b.id, b.owner, b.enabled])).toEqual([
      ['core.behavior.pointer-bindings', 'core', true],
      ['scene.behavior.properties-on-load', 'scene', false],
      ['look.behavior.background-follows-ui', 'canvas', false],
      ['camera.behavior.frame-on-load', 'camera', true],
    ]);
  });

  it('the scene is not kept by default: no behavior that keeps it, its command writes nothing', async () => {
    const p = await make({ features: [testFeature()] });
    await p.commands.run('test.add', { label: 'a' });
    expect(info(p, 'core.behavior.keep-light')).toBeUndefined();
    expect(await p.commands.run('session.keep-light')).toMatchObject({
      ok: true,
      result: { changed: false },
    });
    expect(await storesOf(p.config)!.read('restore')).toBeUndefined();
    // turned on without it: said, never ignored
    const on = { overrides: { 'core.behavior.keep-light': { enabled: true } } };
    await expect(make(on)).rejects.toMatchObject({ code: 'struct.compose.invalid-options' });
  });

  it('`core.behavior.keep-light` keeps the scene after each step through `session.keep-light`', async () => {
    const p = await make({
      features: [testFeature()],
      config: { persist: { keep: { restore: true } } },
    });
    await p.commands.run('test.add', { label: 'a' });
    await p.settle();
    expect(info(p, 'core.behavior.keep-light')?.last).toMatchObject({
      command: 'session.keep-light',
      outcome: { ok: true, result: { changed: true } },
    });
    expect(await storesOf(p.config)!.read('restore')).toMatchObject({ kind: 'session' });

    // steps while a keep runs are kept once after it, after the lane: the last step's scene is what is kept
    const keeps: string[] = [];
    (p as StructPluginInternals).registry.listen('command', (e) => {
      if ((e as CommandRunEvent).id === 'session.keep-light') keeps.push('keep');
    });
    await Promise.all(['b', 'c', 'd'].map((label) => p.commands.run('test.add', { label })));
    await p.settle();
    expect(keeps.length).toBeGreaterThan(0);
    expect(keeps.length).toBeLessThan(3);
    expect(JSON.stringify(await storesOf(p.config)!.read('restore'))).toContain('"d"');
  });

  it('a gesture’s coalesced runs are one step, told once when it ends: keep-light sees a slider’s step', async () => {
    const steps: string[] = [];
    const watch = behavior('probe.behavior.steps', [{ event: 'history' }], (ctx) =>
      ctx.event('history', (e) => steps.push(`${e.kind} ${e.label}`)),
    );
    const p = await make({
      features: [testFeature(), probeFeature([watch])],
      config: { persist: { keep: { restore: true } } },
    });
    await p.commands.run('test.bump', { by: 1 }, { gesture: 'slider' });
    await p.commands.run('test.bump', { by: 2 }, { gesture: 'slider' });
    expect(steps).toEqual([]);
    await p.commands.run('test.add', { label: 'a' });
    await p.settle();
    expect(steps).toEqual(['committed Bump the counter', 'committed Add a group']);
    expect(info(p, 'core.behavior.keep-light')?.last).toMatchObject({ command: 'session.keep-light' });
  });
});

describe('a gesture ends at endGesture (plugin › History)', () => {
  it('N coalesced runs then endGesture are one step told once, at the end; a later run of the key is its own step', async () => {
    const steps: string[] = [];
    const watch = behavior('probe.behavior.steps', [{ event: 'history' }], (ctx) =>
      ctx.event('history', (e) => steps.push(`${e.kind} ${e.label}`)),
    );
    const p = await make({ features: [testFeature(), probeFeature([watch])] });
    for (let i = 1; i <= 5; i++) await p.commands.run('test.bump', { by: i }, { gesture: 'slider' });
    expect(steps).toEqual([]);
    p.commands.endGesture('slider');
    await p.settle();
    expect(steps).toEqual(['committed Bump the counter']);
    expect(p.models.history.steps.value).toHaveLength(1);
    // the same gesture id and coalesce key again: a new step, not the closed one's
    await p.commands.run('test.bump', { by: 1 }, { gesture: 'slider' });
    p.commands.endGesture('slider');
    await p.settle();
    expect(steps).toEqual(['committed Bump the counter', 'committed Bump the counter']);
    expect(p.models.history.steps.value).toHaveLength(2);
  });

  it('a discarded gesture (its runs put back) is no step and tells nothing', async () => {
    const steps: string[] = [];
    const watch = behavior('probe.behavior.steps', [{ event: 'history' }], (ctx) =>
      ctx.event('history', (e) => steps.push(`${e.kind} ${e.label}`)),
    );
    const p = await make({ features: [testFeature(), probeFeature([watch])] });
    await p.commands.run('test.bump', { by: 2 }, { gesture: 'g' });
    await p.commands.run('test.bump', { by: -2 }, { gesture: 'g' });
    p.commands.endGesture('g', { discard: true });
    await p.settle();
    expect(steps).toEqual([]);
    expect(p.models.history.steps.value).toHaveLength(0);
  });
});

describe('params from the engine (plugin › Behaviors › Composed)', () => {
  it('a built-in’s params function is read at the first ask (on: at once, not awaited by creation); a host’s is refused', async () => {
    let seen: unknown;
    const fromEngine: StructBehavior<{ radius: number }> = {
      ...behavior('probe.behavior.engine', [{ event: 'command' }], () => {}),
      params: async (ctx) => {
        seen = ctx.engine;
        return { radius: PD.Numeric(5) } as PD.For<{ radius: number }>;
      },
    } as StructBehavior<{ radius: number }>;
    const p = await make({ features: [testFeature(), probeFeature([fromEngine])] });
    await p.settle();
    expect(seen).toBe((p as StructPluginInternals).host.engine);
    expect(info(p, 'probe.behavior.engine')?.params).toEqual({ radius: 5 });
    expect((await p.behaviors.update('probe.behavior.engine', { radius: 8 })).ok).toBe(true);
    expect((await p.behaviors.update('probe.behavior.engine', { radius: 'x' } as never)).ok).toBe(false);
    const host = { ...fromEngine, id: 'host.behavior.engine' };
    const r = await p.commands.run('behavior.register', { behavior: host });
    expect(r).toMatchObject({ ok: false, code: 'invalid' });
  });

  it('a params function that fails: creation resolves, the behavior listed failed with the reason; on again retries', async () => {
    let fail = true;
    const flaky: StructBehavior<{ radius: number }> = {
      ...behavior('probe.behavior.flaky', [{ event: 'command' }], () => {}),
      params: async () => {
        if (fail) throw new Error('chunk gone');
        return { radius: PD.Numeric(5) } as PD.For<{ radius: number }>;
      },
    } as StructBehavior<{ radius: number }>;
    const p = await make({ features: [testFeature(), probeFeature([flaky])] });
    await p.settle();
    expect(info(p, 'probe.behavior.flaky')).toMatchObject({
      state: 'failed',
      issue: { code: 'struct.behavior.params-failed' },
    });
    expect(issues(p, 'struct.behavior.params-failed')).toHaveLength(1);
    expect((await p.commands.run('behavior.params', { id: 'probe.behavior.flaky' })).ok).toBe(false);
    fail = false;
    await p.behaviors.setEnabled('probe.behavior.flaky', true);
    await p.settle();
    expect(info(p, 'probe.behavior.flaky')).toMatchObject({ state: 'on', params: { radius: 5 } });
  });

  it('`behaviors.explain` says what a behavior does per trigger now: its `explain` over its params; one that throws says nothing', async () => {
    const p = await make({ features: [] });
    const lines = (id: string) => p.behaviors.explain(id as never);
    expect(lines('core.behavior.pointer-bindings')).toContainEqual({
      trigger: 'canvas.click@interact',
      label: 'focus.toggle',
    });
    await p.behaviors.update(
      'core.behavior.pointer-bindings' as never,
      { table: { 'canvas.click@interact': 'camera.reset' } } as never,
    );
    expect(lines('core.behavior.pointer-bindings')).toContainEqual({
      trigger: 'canvas.click@interact',
      label: 'camera.reset',
    });
    const throws: StructBehavior = {
      ...behavior('probe.behavior.explains', [], () => {}),
      explain: () => {
        throw new Error('no');
      },
    };
    expect((await p.behaviors.register(throws)).ok).toBe(true);
    expect(info(p, 'probe.behavior.explains')?.state).toBe('on');
    expect(lines('probe.behavior.explains')).toBeUndefined();
  });
});
