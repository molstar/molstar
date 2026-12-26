/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { until as waitUntil } from '@molstar/test-harness/wait';
import { afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import type { StructPlugin } from '../../plugin.js';
import type { StructExtension } from '../../spec.js';
import { testStructPlugin } from '../../testing.js';
import { standIn, standLog, standStub } from './stand-in.js';

// plugin › Extensions › Lazy (F-COMPOSE-5, EC-220): a stub composes; first use loads and checks against the
// stub, then goes on as the loaded command; a failure restores the stub and a later use retries.

let plugin: StructPlugin | undefined;
// a load is a task, whose runner is its own chunk: loaded once here, so a load starts within microtasks
beforeAll(async () => {
  await import('../../models/run-task.js');
});
afterEach(async () => {
  await plugin?.dispose();
  plugin = undefined;
});

/** A `load` a test resolves or rejects, counting its calls. */
function gate() {
  const calls: { resolve(e: StructExtension): void; reject(e: unknown): void }[] = [];
  return {
    calls,
    load: () =>
      new Promise<StructExtension>((resolve, reject) => {
        calls.push({ resolve, reject });
      }),
  };
}

/** Microtasks until `cond` holds (no timers): a load passes through a task first. */
async function until(cond: () => boolean) {
  await waitUntil(() => !!cond());
  expect(cond()).toBe(true);
}

const stateOf = (p: StructPlugin, id = 'stand') => p.extensions.list.value.find((e) => e.id === id)?.state;

describe('lazy extensions', () => {
  it('F-COMPOSE-5: the stub composes: its commands listed with their titles, its state `stub`, nothing loaded', async () => {
    let loads = 0;
    const log = standLog();
    plugin = await testStructPlugin({
      extensions: [
        standStub(async () => {
          loads++;
          return standIn(log);
        }),
      ],
    });
    expect(plugin.commands.get('stand.set')?.title).toBe('Set the stand-in');
    expect(plugin.extensions.list.value).toEqual([
      { id: 'stand', title: 'Stand-in', lazy: true, mounted: false, state: 'stub' },
    ]);
    expect(loads).toBe(0);
    expect(log.events).toEqual([]);
    expect((plugin.models as { ext: object }).ext).not.toHaveProperty('stand');
  });

  it('F-COMPOSE-5: the first run loads it, checks it, replays the call: one outcome, the loaded command’s', async () => {
    const log = standLog();
    const g = gate();
    plugin = await testStructPlugin({ extensions: [standStub(g.load)] });
    const first = plugin.commands.run('stand.set', { value: 3 });
    const second = plugin.commands.run('stand.set', { value: 4 });
    await until(() => g.calls.length > 0);
    expect(stateOf(plugin)).toBe('loading');
    // two runs while it loads: one load
    expect(g.calls).toHaveLength(1);
    const ext = standIn(log);
    g.calls[0].resolve(ext);
    const [a, b] = await Promise.all([first, second]);
    expect(a).toMatchObject({ ok: true, value: { value: 3 } });
    expect(b).toMatchObject({ ok: true, value: { value: 4 } });
    expect(ext.value.value).toBe(4);
    expect(stateOf(plugin)).toBe('loaded');
    expect(log.events).toEqual(['hook:engine:models', 'models', 'init', 'register']);
    // the loaded definition answers from now on: its params, its effect
    expect(plugin.commands.get('stand.set')?.effect).toBe('view');
    expect(plugin.commands.get('stand.info')?.effect).toBe('output');
    expect((plugin.models as { ext: Record<string, object> }).ext.stand).toHaveProperty('value');
  });

  it('a stub command run inside a group replays in that group: one step, all or nothing', async () => {
    const log = standLog();
    const ext = standIn(log);
    plugin = await testStructPlugin({ extensions: [standStub(async () => ext)] });
    const r = await plugin.commands.group('Two runs', async (s) => {
      const one = await s.run('stand.set', { value: 7 });
      expect(one.ok).toBe(true);
      return 'done';
    });
    expect(r).toMatchObject({ ok: true, value: 'done' });
    expect(ext.value.value).toBe(7);
  });

  it('the menu’s path (the stub’s own run, from inside the manager) loads and replays too', async () => {
    const log = standLog();
    const ext = standIn(log);
    plugin = await testStructPlugin({ extensions: [standStub(async () => ext)] });
    const def = plugin.commands.get('stand.set')!;
    const r = (await def.run({ value: 5 }, {} as never, new AbortController().signal, {})) as { data?: unknown };
    expect(r.data).toEqual({ value: 5 });
    expect(ext.value.value).toBe(5);
  });

  it('EC-220: a failed load is all or nothing: the stub stays, the run fails naming it, a later run retries', async () => {
    const log = standLog();
    const g = gate();
    plugin = await testStructPlugin({ extensions: [standStub(g.load)] });
    const failed = plugin.commands.run('stand.set', { value: 1 });
    await until(() => g.calls.length > 0);
    g.calls[0].reject(new Error('the network is down'));
    const r = await failed;
    expect(r.ok).toBe(false);
    if (!r.ok) {
      expect(r.code).toBe('failed');
      expect(r.message).toBe('"stand" could not load: the network is down');
      expect(r.detail).toMatchObject({ code: 'struct.extension.failed' });
    }
    expect(plugin.extensions.list.value[0]).toMatchObject({
      state: 'failed',
      error: { code: 'struct.extension.failed' },
    });
    expect(plugin.issues.value.at(-1)).toMatchObject({ code: 'struct.extension.failed', source: 'stand' });
    expect(plugin.commands.get('stand.set')?.title).toBe('Set the stand-in');
    // the retry
    const again = plugin.commands.run('stand.set', { value: 2 });
    await until(() => g.calls.length > 1);
    expect(g.calls).toHaveLength(2);
    const ext = standIn(log);
    g.calls[1].resolve(ext);
    expect(await again).toMatchObject({ ok: true, value: { value: 2 } });
    expect(stateOf(plugin)).toBe('loaded');
  });

  it('EC-220: a chunk gone after a deploy says to reload, one the network did not bring does not', async () => {
    vi.stubGlobal('fetch', async () => new Response(null, { status: 404 }));
    plugin = await testStructPlugin({
      extensions: [
        standStub(() =>
          Promise.reject(new TypeError('Failed to fetch dynamically imported module: https://example.org/chunk-x.js')),
        ),
      ],
    });
    const r = await plugin.extensions.load('stand');
    expect(r).toMatchObject({ ok: false, code: 'struct.extension.stale' });
    if (!r.ok) expect(r.message).toBe('A newer version is available: reload ("stand" could not load)');
    vi.stubGlobal('fetch', () => Promise.reject(new TypeError('Failed to fetch')));
    expect(await plugin.extensions.load('stand')).toMatchObject({ ok: false, code: 'struct.extension.failed' });
  });

  it('EC-220: what it brings is checked against its stub: an undeclared command fails the load, nothing kept', async () => {
    const log = standLog();
    let fixed = false;
    plugin = await testStructPlugin({
      extensions: [standStub(async () => standIn(log, { extraCommand: !fixed }))],
    });
    const r = await plugin.extensions.load('stand');
    expect(r).toMatchObject({ ok: false, code: 'struct.extension.stub-mismatch' });
    if (!r.ok) expect(r.message).toContain('stand.extra');
    // undone in reverse: its init never ran, its engine hook and models undone
    expect(log.events).toEqual(['hook:engine:models', 'models', '-hook', '-registrar']);
    expect((plugin.models as { ext: object }).ext).not.toHaveProperty('stand');
    expect(plugin.commands.get('stand.extra')).toBeUndefined();
    fixed = true;
    expect(await plugin.extensions.load('stand')).toEqual({ ok: true });
  });

  it('EC-220: a behavior or a session kind its stub does not declare fails the load before anything changes', async () => {
    const log = standLog();
    const other = { ...standIn(log), behaviors: [{ ...standIn(log).behaviors![0], id: 'stand.behavior.other' }] };
    plugin = await testStructPlugin({ extensions: [standStub(async () => other)] });
    const r = await plugin.extensions.load('stand');
    expect(r).toMatchObject({ ok: false, code: 'struct.extension.stub-mismatch' });
    if (!r.ok) expect(r.message).toContain('stand.behavior.other');
    expect(log.events).toEqual([]);
  });

  it('a lazy part’s behavior overrides apply when it loads (checked against its stub at creation)', async () => {
    const log = standLog();
    plugin = await testStructPlugin({
      extensions: [standStub(async () => standIn(log))],
      overrides: { 'stand.behavior.echo': { enabled: false, params: { times: 3 } } } as never,
    });
    expect(plugin.models.behaviors.value.find((b) => b.id === 'stand.behavior.echo')).toBeUndefined();
    await plugin.extensions.load('stand');
    const echo = plugin.models.behaviors.value.find((b) => b.id === 'stand.behavior.echo');
    expect(echo).toMatchObject({ owner: 'stand', enabled: false, params: { times: 3 } });
    // off: never registered
    expect(log.events).not.toContain('register');
  });

  it('an override `null` of a lazy part’s command leaves it out of the stub and of the load', async () => {
    const log = standLog();
    plugin = await testStructPlugin({
      extensions: [standStub(async () => standIn(log))],
      overrides: { 'stand.command.stand.info': null },
    });
    expect(plugin.commands.get('stand.info')).toBeUndefined();
    await plugin.extensions.load('stand');
    expect(plugin.commands.get('stand.info')).toBeUndefined();
    expect(plugin.commands.get('stand.set')).toBeDefined();
  });

  it('EC-220: a load the plugin’s disposal overtakes ends as disposed, nothing activated', async () => {
    const log = standLog();
    const g = gate();
    plugin = await testStructPlugin({ extensions: [standStub(g.load)] });
    const loading = plugin.extensions.load('stand');
    await until(() => g.calls.length > 0);
    // disposal never waits for a chunk: the load lands after it, finds the plugin gone and activates nothing
    await plugin.dispose();
    g.calls[0].resolve(standIn(log));
    expect(await loading).toMatchObject({ ok: false, code: 'struct.plugin.disposed' });
    expect(log.events).toEqual([]);
    plugin = undefined;
  });

  it('a lazy part unloaded with the plugin: its engine hook, init and behaviors undone in reverse', async () => {
    const log = standLog();
    plugin = await testStructPlugin({ extensions: [standStub(async () => standIn(log))] });
    await plugin.extensions.load('stand');
    await plugin.dispose();
    plugin = undefined;
    expect(log.events).toEqual([
      'hook:engine:models',
      'models',
      'init',
      'register',
      '-init',
      '-register',
      '-hook',
      '-registrar',
    ]);
  });

  it('a stub’s declared params: its form opens before it loads, and wrong args are refused without loading it', async () => {
    let loads = 0;
    plugin = await testStructPlugin({
      extensions: [
        standStub(async () => {
          loads++;
          return standIn(standLog());
        }),
      ],
    });
    expect(plugin.commands.open('stand.set').kind).toBe('form');
    const r = await plugin.commands.run('stand.set', { value: 'four' } as never);
    expect(r).toMatchObject({ ok: false, code: 'invalid', field: 'value' });
    expect(loads).toBe(0);
  });

  it('a stub is the whole definition but the run: greyed, asked for and told as the loaded command would be', async () => {
    const stub = standStub(async () => standIn(standLog()));
    const commands = stub.stub.commands!.map((c) =>
      c.id === 'stand.set' ? { ...c, effect: undefined, ask: false, when: () => 'Not yet.', on: () => true } : c,
    );
    plugin = await testStructPlugin({ extensions: [{ ...stub, stub: { ...stub.stub, commands } }] });
    expect(plugin.commands.catalogue().find((c) => c.id === 'stand.set')).toMatchObject({
      asks: false,
      reason: 'Not yet.',
      on: true,
      arguments: [{ name: 'value' }],
    });
    expect(plugin.commands.open('stand.set')).toEqual({ kind: 'blocked', reason: 'Not yet.' });
    expect(stateOf(plugin)).toBe('stub');
  });

  it('a menu or key run of a stub command is one run: one outcome, the loaded command’s, its effect declared or not', async () => {
    for (const effect of [undefined, 'output'] as const) {
      const stub = standStub(async () => standIn(standLog()));
      const commands = stub.stub.commands!.map((c) => (c.id === 'stand.info' && effect ? { ...c, effect } : c));
      plugin = await testStructPlugin({ extensions: [{ ...stub, stub: { ...stub.stub, commands } }] });
      const seen: string[] = [];
      const sub = plugin.commands.outcomes.subscribe((o) => seen.push(`${o.command.id}:${o.kind}`));
      const opened = plugin.commands.open('stand.info');
      if (opened.kind !== 'loading') throw new Error(opened.kind);
      const then = await opened.result;
      if (then.kind !== 'ran') throw new Error(then.kind);
      expect(await then.result).toMatchObject({ data: { value: 0 } });
      sub.unsubscribe();
      expect(seen).toEqual(['stand.info:done']);
      await plugin.dispose();
      plugin = undefined;
    }
  });

  it('a stub that does not say what it takes: its first pick asks as its second, a run’s args are checked', async () => {
    const make = () => {
      const stub = standStub(async () => standIn(standLog()));
      const commands = stub.stub.commands!.map(({ params: _p, effect: _e, ...c }) => c);
      return testStructPlugin({ extensions: [{ ...stub, stub: { ...stub.stub, commands } }] });
    };
    plugin = await make();
    const entry = () => plugin!.commands.catalogue().find((c) => c.id === 'stand.set');
    expect(entry()).toMatchObject({ unloaded: true, arguments: [] });
    const opened = plugin.commands.open('stand.set');
    expect(opened.kind).toBe('loading');
    if (opened.kind === 'loading') expect((await opened.result).kind).toBe('form');
    expect(plugin.commands.open('stand.set').kind).toBe('form');
    expect(entry()).toMatchObject({ arguments: [{ name: 'value', kind: 'number' }] });
    await plugin.dispose();
    plugin = await make();
    expect(await plugin.commands.run('stand.set', { value: 'four' } as never)).toMatchObject({ code: 'invalid' });
  });

  it('a cancel while a stub command’s part loads reaches it: nothing runs once it lands', async () => {
    const g = gate();
    plugin = await testStructPlugin({ extensions: [standStub(g.load)] });
    const ext = standIn(standLog());
    const seen: string[] = [];
    const sub = plugin.commands.outcomes.subscribe((o) => seen.push(`${o.command.id}:${o.kind}`));
    const run = plugin.commands.run('stand.set', { value: 5 });
    await until(() => g.calls.length > 0);
    // the menu's path: its form's run, cancelled by the manager
    const opened = plugin.commands.open('stand.set', { values: { value: 6 } });
    expect(opened.kind).toBe('form');
    if (opened.kind !== 'form') return;
    const confirming = opened.invocation.confirm();
    await until(() => opened.invocation.state.value.status === 'running');
    expect(plugin.commands.cancel()).toBe(true);
    g.calls[0].resolve(ext);
    await confirming;
    await run;
    sub.unsubscribe();
    expect(ext.value.value).toBe(5);
    expect(seen).toContain('stand.set:cancelled');
  });
});
