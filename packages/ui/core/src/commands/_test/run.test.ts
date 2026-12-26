/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A host's run and concurrency by effect (commands §4.6–4.7).

import { describe, expect, it } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { State } from '@molstar/core/reactive';
import { CommandManager } from '../manager.js';
import type {
  CommandDefinition,
  CommandEffect,
  CommandFormats,
  CommandOutcome,
  CommandResult,
  CommandRunOptions,
} from '../types.js';
import { paramField } from '../../forms/param-fields.js';

interface Ctx {
  log: string[];
  ready: boolean;
}

const tick = () => new Promise((r) => setTimeout(r, 0));

const formats: CommandFormats<Ctx> = {
  get: (name) =>
    name === 'entry'
      ? {
          check: (v) => (/^s-\d{3}$/.test(v) ? { ok: true, value: v } : { ok: false, message: `"${v}" is not an id.` }),
          complete: () => [],
        }
      : undefined,
};

function make(commands: CommandDefinition<Ctx>[]) {
  const context = new State<Ctx>({ log: [], ready: true });
  const manager = new CommandManager<Ctx>({ readParam: paramField, context: context.asReadonly, formats });
  manager.register(commands);
  const outcomes: CommandOutcome<Ctx>[] = [];
  manager.outcomes.subscribe((o) => outcomes.push(o));
  const log = () => context.value.log;
  const write = (line: string) => context.set({ ...context.value, log: [...context.value.log, line] });
  return { manager, context, outcomes, log, write };
}

/** A command that waits for `finish()`; it honors its signal (rejects on abort) unless told not to. */
function gated(id: string, effect: CommandEffect | undefined, write: (line: string) => void, honor = true) {
  const finishes: (() => void)[] = [];
  const command: CommandDefinition<Ctx> = {
    id,
    title: id,
    category: 'Test',
    ...(effect ? { effect } : {}),
    run: (_args, _ctx, signal) =>
      new Promise<CommandResult>((resolve, reject) => {
        write(`start ${id}`);
        finishes.push(() => {
          write(`end ${id}`);
          resolve({ message: id });
        });
        if (honor) signal.addEventListener('abort', () => reject(new Error('aborted')));
      }),
  };
  return { command, finish: () => finishes.shift()?.() };
}

const load: CommandDefinition<Ctx> = {
  id: 'data.load',
  title: 'Load…',
  category: 'Data',
  fields: { entry: { format: 'entry' } },
  params: () => ({
    entry: PD.Text('s-102'),
    source: PD.Select('archive', [
      ['archive', 'Archive'],
      ['afdb', 'Model DB'],
    ]),
    count: PD.Numeric(1, { min: 1, max: 10 }),
  }),
  when: (ctx) => (ctx.ready ? true : 'Not ready.'),
  check: (args) => (args.source === 'afdb' && args.count !== 1 ? 'Model DB loads one at a time.' : undefined),
  dryRun: (args) => ({ added: [(args as { entry: string }).entry] }),
  run: (args, ctx) => {
    ctx.log.push(`loaded ${args.entry} from ${args.source}`);
    return { message: `Loaded ${args.entry}`, undoable: true };
  },
};

describe('run(id, args, options)', () => {
  it('runs a command with given args, without an invocation, completing them with the defaults', async () => {
    const { manager, outcomes } = make([load]);
    const r = await manager.run('data.load', { entry: 's-103' }, { origin: 'person' });
    expect(r).toEqual({ ok: true, message: 'Loaded s-103', result: { message: 'Loaded s-103', undoable: true } });
    expect(manager.context.value.log).toEqual(['loaded s-103 from archive']);
    expect(manager.active.value).toBeUndefined();
    expect(outcomes).toMatchObject([{ kind: 'done', result: { message: 'Loaded s-103' } }]);
    // A `run` is not a pick: the recents stay.
    expect(manager.recents.value).toEqual([]);
  });

  it('a command without params runs with the values it is opened with, however it is opened', async () => {
    const got: object[] = [];
    const checked: object[] = [];
    const { manager } = make([
      {
        id: 't.size',
        title: 'Set the size',
        category: 'T',
        defaults: () => ({ size: 1, unit: 'px' }),
        presets: () => [{ id: 'large', title: 'large', values: { size: 9 } }],
        check: (args) => {
          checked.push(args);
          return undefined;
        },
        run: (args) => {
          got.push(args);
          return {};
        },
      },
    ]);
    const ran = async (r: ReturnType<typeof manager.open>) => {
      expect(r.kind).toBe('ran');
      if (r.kind === 'ran') await r.result;
    };
    // a preset's row, a button's or a menu entry's values, plain, a host's
    await ran(manager.open('t.size', { preset: 'large' }));
    await ran(manager.open('t.size', { values: { size: 5 } }));
    manager.resolve({ command: 't.size', values: { size: 7 } })!.run!();
    await tick();
    await ran(manager.open('t.size'));
    await manager.run('t.size', { size: 3 });
    expect(got).toEqual([9, 5, 7, 1, 3].map((size) => ({ size, unit: 'px' })));
    expect(checked).toEqual(got);
  });

  it("a result's data is the value; a throw is failed, with the code it carried", async () => {
    const coded = Object.assign(new Error('No entry nope-9.'), { code: 'app.load.not-found', data: { id: 'nope-9' } });
    const { manager } = make([
      { id: 't.data', title: 'Data', category: 'T', run: () => ({ data: { count: 3 } }) },
      {
        id: 't.throw',
        title: 'Throw',
        category: 'T',
        run: () => {
          throw coded;
        },
      },
    ]);
    const r = await manager.run<{ count: number }>('t.data');
    expect(r.ok && r.value?.count).toBe(3);
    expect(await manager.run('t.throw')).toEqual({
      ok: false,
      code: 'failed',
      message: 'No entry nope-9.',
      detail: { code: 'app.load.not-found', data: { id: 'nope-9' } },
    });
  });

  it("a result's changed reaches the caller: false is nothing changed", async () => {
    const { manager } = make([
      { id: 't.same', title: 'Same', category: 'T', run: () => ({ changed: false }) },
      { id: 't.new', title: 'New', category: 'T', run: () => ({ changed: true, undoable: true }) },
    ]);
    expect(await manager.run('t.same')).toEqual({ ok: true, result: { changed: false } });
    expect(await manager.run('t.new')).toMatchObject({ ok: true, result: { changed: true, undoable: true } });
  });

  it('a command reads its origin', async () => {
    let got: CommandRunOptions | undefined;
    const { manager } = make([
      {
        id: 't.origin',
        title: 'Origin',
        category: 'T',
        run: (_a, _c, signal, options) => {
          got = options;
          expect(options?.signal).toBe(signal);
          return {};
        },
      },
    ]);
    await manager.run('t.origin', {}, { origin: 'link', gesture: 'drag-1' });
    expect(got).toMatchObject({ origin: 'link', gesture: 'drag-1' });
    expect(got?.dryRun).toBeUndefined();
    // Every path passes options: a run without them still gets the manager's onProgress.
    await manager.run('t.origin');
    expect(got?.origin).toBeUndefined();
    expect(typeof got?.onProgress).toBe('function');
    expect(got?.callerSignal).toBeUndefined();
    // the caller's signal, beside the manager's own: a host finds the run a nested run is part of by it
    const parent = new AbortController().signal;
    await manager.run('t.origin', {}, { signal: parent });
    expect(got?.callerSignal).toBe(parent);
    expect(got?.signal).not.toBe(parent);
  });

  it('progress reaches the caller and `runs`', async () => {
    const { manager } = make([]);
    let report: ((p: { current: number; max: number; label?: string }) => void) | undefined;
    let finish = () => {};
    manager.register([
      {
        id: 't.export',
        title: 'Export',
        category: 'T',
        effect: 'output',
        params: () => ({ tiles: PD.Numeric(4) }),
        run: (_a, _c, _s, options) =>
          new Promise<CommandResult>((resolve) => {
            report = options?.onProgress;
            finish = () => resolve({});
          }),
      },
    ]);
    const seen: unknown[] = [];
    const r = manager.run('t.export', {}, { onProgress: (p) => seen.push(p) });
    await tick();
    report?.({ current: 1, max: 4, label: 'Tiles' });
    expect(seen).toEqual([{ current: 1, max: 4, label: 'Tiles' }]);
    expect(manager.runs.value[0].progress).toEqual({ current: 1, max: 4, label: 'Tiles' });
    finish();
    await r;
    expect(manager.runs.value).toEqual([]);
    // The menu's run reports to `runs` too.
    const opened = manager.open('t.export', { values: { tiles: 4 } });
    if (opened.kind !== 'form') throw new Error('expected a form');
    const confirmed = opened.invocation.confirm();
    await tick();
    report?.({ current: 2, max: 4 });
    expect(manager.runs.value[0].progress).toEqual({ current: 2, max: 4 });
    finish();
    await confirmed;
  });

  it('an unknown command is not-found', async () => {
    const { manager } = make([load]);
    expect(await manager.run('data.nope')).toMatchObject({ ok: false, code: 'not-found' });
  });

  it('an unknown command names the nearest there is; the app’s own words for it win', async () => {
    const { manager, context } = make([load]);
    const near = 'No command "data.laod": did you mean "data.load"?';
    expect(await manager.run('data.laod')).toMatchObject({ message: near });
    expect(await manager.load('data.laod')).toMatchObject({ message: near });
    expect(manager.open('data.laod')).toEqual({ kind: 'blocked', reason: near });
    const app = new CommandManager<Ctx>({
      context: context.asReadonly,
      unknown: async (id) => (id === 'a.b' ? 'A part brings a.b.' : undefined),
    });
    expect(await app.run('a.b')).toEqual({ ok: false, code: 'not-found', message: 'A part brings a.b.' });
    expect(await app.run('a.c')).toEqual({ ok: false, code: 'not-found', message: 'No command "a.c".' });
  });

  it('an unknown key is invalid, naming the allowed keys (EC-246)', async () => {
    const { manager, log } = make([load]);
    const r = await manager.run('data.load', { entry: 's-102', colour: 'red' });
    expect(r).toMatchObject({ ok: false, code: 'invalid', field: 'colour', allowed: ['entry', 'source', 'count'] });
    expect(r.ok ? '' : r.message).toContain('entry, source, count');
    expect(log()).toEqual([]);
  });

  it('a value out of range is invalid, naming the range or the options (EC-246)', async () => {
    const { manager, log } = make([load]);
    expect(await manager.run('data.load', { count: 11 })).toMatchObject({
      code: 'invalid',
      field: 'count',
      allowed: ['1–10'],
    });
    expect(await manager.run('data.load', { source: 'elsewhere' })).toMatchObject({
      code: 'invalid',
      field: 'source',
      allowed: ['archive', 'afdb'],
    });
    expect(await manager.run('data.load', { count: '2' })).toMatchObject({ code: 'invalid', field: 'count' });
    expect(log()).toEqual([]);
  });

  it('asks what the menu asks: when, the formats, check', async () => {
    const { manager, context, log } = make([load]);
    expect(await manager.run('data.load', { entry: 'nope' })).toMatchObject({
      code: 'invalid',
      field: 'entry',
      message: '"nope" is not an id.',
    });
    expect(await manager.run('data.load', { source: 'afdb', count: 2 })).toMatchObject({
      code: 'invalid',
      message: 'Model DB loads one at a time.',
    });
    context.set({ ...context.value, ready: false });
    expect(await manager.run('data.load')).toEqual({ ok: false, code: 'blocked', message: 'Not ready.' });
    expect(log()).toEqual([]);
  });

  it("when and check may say why for a program: the outcome's detail, the menu's message", async () => {
    const needs = { message: 'Needs a canvas.', code: 'app.command.needs-missing', data: { needs: ['canvas'] } };
    const confirm = { message: 'Clearing loses 3 steps.', code: 'app.command.confirm-required' };
    const { manager } = make([
      { id: 't.image', title: 'Image', category: 'T', when: () => needs, run: () => ({}) },
      {
        id: 't.clear',
        title: 'Clear…',
        category: 'T',
        params: () => ({ confirm: PD.Boolean(false) }),
        check: (args) => (args.confirm ? undefined : confirm),
        run: () => ({ message: 'Cleared' }),
      },
    ]);
    // run: `when`'s object is `blocked`, `check`'s is `invalid`, each with its detail.
    expect(await manager.run('t.image')).toEqual({
      ok: false,
      code: 'blocked',
      message: 'Needs a canvas.',
      detail: { code: 'app.command.needs-missing', data: { needs: ['canvas'] } },
    });
    expect(await manager.run('t.clear')).toEqual({
      ok: false,
      code: 'invalid',
      message: 'Clearing loses 3 steps.',
      detail: { code: 'app.command.confirm-required' },
    });
    // A refusal's `field` is the outcome's and the form's.
    const named = make([
      {
        id: 't.f',
        title: 'F',
        category: 'T',
        check: () => ({ message: 'No.', code: 'a.b', field: 'x' }),
        run: () => ({}),
      },
    ]).manager;
    expect(await named.run('t.f')).toEqual({
      ok: false,
      code: 'invalid',
      message: 'No.',
      field: 'x',
      detail: { code: 'a.b' },
    });
    expect(await manager.run('t.clear', { confirm: true })).toMatchObject({ ok: true, message: 'Cleared' });
    // describe: the message as the reason, the object as the detail.
    expect(manager.describe('t.image')).toEqual({ available: false, reason: 'Needs a canvas.', detail: needs });
    // The menu greys and explains with the message.
    expect(manager.blocked(manager.get('t.image')!)).toBe('Needs a canvas.');
    expect(manager.query('image').matches[0]).toMatchObject({ blocked: 'Needs a canvas.' });
    expect(manager.open('t.image')).toEqual({ kind: 'blocked', reason: 'Needs a canvas.' });
    // The invocation shows check's message.
    const opened = manager.open('t.clear', { values: { confirm: false } });
    if (opened.kind !== 'form') throw new Error('expected a form');
    await opened.invocation.confirm();
    expect(opened.invocation.state.value.error?.message).toBe('Clearing loses 3 steps.');
  });

  it('when returning a bare object without a message does not compile', () => {
    const bad: CommandDefinition<Ctx> = {
      id: 't.bad',
      title: 'Bad',
      category: 'T',
      // @ts-expect-error `when` answers true, a string or { message, code, data? }
      when: () => ({ code: 'x' }),
      run: () => ({}),
    };
    expect(bad.id).toBe('t.bad');
  });

  it('a dry run returns what would change and changes nothing', async () => {
    const { manager, outcomes, log } = make([load]);
    const r = await manager.run('data.load', { entry: 's-103' }, { dryRun: true });
    expect(r).toEqual({ ok: true, value: { added: ['s-103'] }, result: {} });
    expect(log()).toEqual([]);
    expect(outcomes).toEqual([]);
    const plain: CommandDefinition<Ctx> = { id: 't.plain', title: 'Plain', category: 'T', run: () => ({}) };
    manager.register([plain]);
    expect(await manager.run('t.plain', {}, { dryRun: true })).toMatchObject({ code: 'invalid' });
  });

  it('a dry run reads the origin from its options', async () => {
    let got: CommandRunOptions | undefined;
    const { manager } = make([
      {
        id: 't.plan',
        title: 'Plan',
        category: 'T',
        dryRun: (_a, _c, signal, options) => {
          got = options;
          expect(options?.signal).toBe(signal);
          return 'plan';
        },
        run: () => ({}),
      },
    ]);
    expect(await manager.run('t.plan', {}, { dryRun: true, origin: 'link' })).toMatchObject({ value: 'plan' });
    expect(got?.origin).toBe('link');
    expect(got?.dryRun).toBeUndefined();
  });

  it('aborting the signal before the effect lands returns aborted', async () => {
    const { manager, write, log, outcomes } = make([]);
    const slow = gated('t.slow', 'commit', write);
    manager.register([slow.command]);
    const before = new AbortController();
    before.abort();
    expect(await manager.run('t.slow', {}, { signal: before.signal, origin: 'person' })).toMatchObject({
      code: 'aborted',
    });
    expect(log()).toEqual([]);
    const during = new AbortController();
    const r = manager.run('t.slow', {}, { signal: during.signal, origin: 'person' });
    await tick();
    during.abort();
    expect(await r).toMatchObject({ ok: false, code: 'aborted' });
    expect(outcomes.map((o) => o.kind)).toEqual(['cancelled', 'cancelled']);
    expect(manager.runs.value).toEqual([]);
  });

  it('an abort after the effect landed is done: the effect is there', async () => {
    const { manager, write } = make([]);
    const stubborn = gated('t.stubborn', 'commit', write, false);
    manager.register([stubborn.command]);
    const abort = new AbortController();
    const r = manager.run('t.stubborn', {}, { signal: abort.signal });
    await tick();
    abort.abort();
    stubborn.finish();
    expect(await r).toMatchObject({ ok: true, result: { message: 't.stubborn' } });
  });

  it('a lazy command source is made and awaited before its run', async () => {
    const { manager } = make([]);
    manager.registerLazy({ make: () => ({ commands: [load], groups: [] }) });
    expect(await manager.run('data.load', { entry: 's-105' })).toMatchObject({ ok: true });
    expect(manager.context.value.log).toEqual(['loaded s-105 from archive']);
  });
});

describe('concurrency by effect', () => {
  it('a view run beside a commit', async () => {
    const { manager, write, log } = make([]);
    const commit = gated('t.commit', undefined, write);
    const view = gated('t.view', 'view', write);
    const read = gated('t.read', 'read', write);
    manager.register([commit.command, view.command, read.command]);
    const c = manager.run('t.commit');
    const v = manager.run('t.view');
    const rd = manager.run('t.read');
    await tick();
    expect(log()).toEqual(['start t.commit', 'start t.view', 'start t.read']);
    expect(manager.running.value?.command.id).toBe('t.commit');
    expect(manager.runs.value.map((r) => [r.command.id, r.effect, r.status])).toEqual([
      ['t.commit', 'commit', 'running'],
      ['t.view', 'view', 'running'],
      ['t.read', 'read', 'running'],
    ]);
    view.finish();
    read.finish();
    expect(await v).toMatchObject({ ok: true });
    expect(await rd).toMatchObject({ ok: true });
    commit.finish();
    expect(await c).toMatchObject({ ok: true });
    expect(manager.runs.value).toEqual([]);
    expect(manager.running.value).toBeUndefined();
  });

  it('a commit queued behind a commit', async () => {
    const { manager, write, log } = make([]);
    const a = gated('t.a', 'commit', write);
    const b = gated('t.b', 'commit', write);
    manager.register([a.command, b.command]);
    const ra = manager.run('t.a');
    const rb = manager.run('t.b');
    await tick();
    expect(log()).toEqual(['start t.a']);
    expect(manager.runs.value.map((r) => r.status)).toEqual(['running', 'queued']);
    a.finish();
    await ra;
    await tick();
    expect(log()).toEqual(['start t.a', 'end t.a', 'start t.b']);
    expect(manager.running.value?.command.id).toBe('t.b');
    b.finish();
    expect(await rb).toMatchObject({ ok: true });
  });

  it('an output waits for the commit', async () => {
    const { manager, write, log } = make([]);
    const commit = gated('t.commit', 'commit', write);
    const output = gated('t.export', 'output', write);
    manager.register([commit.command, output.command]);
    const c = manager.run('t.commit');
    const o = manager.run('t.export');
    await tick();
    expect(log()).toEqual(['start t.commit']);
    commit.finish();
    await c;
    await tick();
    expect(log()).toEqual(['start t.commit', 'end t.commit', 'start t.export']);
    output.finish();
    expect(await o).toMatchObject({ ok: true });
  });

  it('history refused while a commit runs (EC-130)', async () => {
    const { manager, write, log } = make([]);
    const commit = gated('t.commit', 'commit', write);
    const undo = gated('history.undo', 'history', write);
    manager.register([commit.command, undo.command]);
    const c = manager.run('t.commit');
    await tick();
    expect(await manager.run('history.undo')).toEqual({
      ok: false,
      code: 'blocked',
      message: 't.commit is still running.',
    });
    expect(manager.open('history.undo')).toEqual({ kind: 'blocked', reason: 't.commit is still running.' });
    commit.finish();
    await c;
    const u = manager.run('history.undo');
    await tick();
    expect(log()).toEqual(['start t.commit', 'end t.commit', 'start history.undo']);
    undo.finish();
    expect(await u).toMatchObject({ ok: true });
  });

  it('describe says whether a run would start: when, and history while the lane is busy', async () => {
    const { manager, write, context } = make([load]);
    const commit = gated('t.commit', 'commit', write);
    const undo = gated('history.undo', 'history', write);
    manager.register([commit.command, undo.command]);
    expect(manager.describe('t.nope')).toBeUndefined();
    expect(manager.describe('history.undo')).toEqual({ available: true });
    const c = manager.run('t.commit');
    await tick();
    expect(manager.describe('history.undo')).toEqual({ available: false, reason: 't.commit is still running.' });
    // A commit behind a busy lane queues: available.
    expect(manager.describe('data.load')).toEqual({ available: true });
    context.set({ ...context.value, ready: false });
    expect(manager.describe('data.load')).toEqual({ available: false, reason: 'Not ready.' });
    commit.finish();
    await c;
  });

  it('abort of a queued commit', async () => {
    const { manager, write, log, outcomes } = make([]);
    const a = gated('t.a', 'commit', write);
    const b = gated('t.b', 'commit', write);
    const c = gated('t.c', 'commit', write);
    manager.register([a.command, b.command, c.command]);
    const abort = new AbortController();
    const ra = manager.run('t.a', {}, { origin: 'person' });
    const rb = manager.run('t.b', {}, { signal: abort.signal, origin: 'person' });
    const rc = manager.run('t.c', {}, { origin: 'person' });
    await tick();
    abort.abort();
    // It leaves the queue without running; the one behind it keeps its place.
    expect(await rb).toMatchObject({ ok: false, code: 'aborted' });
    expect(manager.runs.value.map((r) => [r.command.id, r.status])).toEqual([
      ['t.a', 'running'],
      ['t.c', 'queued'],
    ]);
    a.finish();
    await ra;
    await tick();
    c.finish();
    await rc;
    expect(log()).toEqual(['start t.a', 'end t.a', 'start t.c', 'end t.c']);
    // The aborted one reported too, as any run (cancelled), when it left the queue.
    expect(outcomes.map((o) => o.kind)).toEqual(['cancelled', 'done', 'done']);
  });

  it('a menu run and a host run share the lane: the menu refuses, its form waits, the host queues', async () => {
    const { manager, write, log, outcomes } = make([]);
    const host = gated('t.host', 'commit', write);
    const menu: CommandDefinition<Ctx> = {
      id: 't.menu',
      title: 'Menu…',
      category: 'Test',
      params: () => ({ name: PD.Text('x') }),
      defaults: () => ({ name: 'x' }),
      run: (args) => {
        write(`menu ${args.name}`);
        return { message: 'menu' };
      },
    };
    const view = gated('t.view', 'view', write);
    manager.register([host.command, menu, view.command]);
    // A form opened while the lane is free; then a host's commit takes the lane.
    const opened = manager.open('t.menu');
    if (opened.kind !== 'form') throw new Error('expected a form');
    const h = manager.run('t.host', {}, { origin: 'person' });
    await tick();
    // The menu's open of a lane command says it is running; a view runs beside.
    expect(manager.open('t.menu')).toMatchObject({ kind: 'blocked', reason: 't.host is still running.' });
    const v = manager.run('t.view', {}, { origin: 'person' });
    // The person confirms the open form: its run waits in the lane behind the host's.
    const confirmed = opened.invocation.confirm();
    await tick();
    expect(manager.runs.value.map((r) => [r.command.id, r.status])).toEqual([
      ['t.host', 'running'],
      ['t.view', 'running'],
      ['t.menu', 'queued'],
    ]);
    expect(log()).toEqual(['start t.host', 'start t.view']);
    host.finish();
    await h;
    expect((await confirmed)?.message).toBe('menu');
    expect(log()).toEqual(['start t.host', 'start t.view', 'end t.host', 'menu x']);
    view.finish();
    await v;
    expect(outcomes.map((o) => [o.kind, o.command.id])).toEqual([
      ['blocked', 't.menu'],
      ['done', 't.host'],
      ['done', 't.menu'],
      ['done', 't.view'],
    ]);
    expect(manager.recents.value).toEqual(['t.menu']);
  });

  it('cancel of a queued form ends it cancelled; cancel by id stops a host run', async () => {
    const { manager, write, outcomes } = make([]);
    const host = gated('t.host', 'commit', write);
    const menu: CommandDefinition<Ctx> = {
      id: 't.menu',
      title: 'Menu…',
      category: 'Test',
      params: () => ({ name: PD.Text('x') }),
      defaults: () => ({ name: 'x' }),
      run: () => ({}),
    };
    manager.register([host.command, menu]);
    const opened = manager.open('t.menu');
    if (opened.kind !== 'form') throw new Error('expected a form');
    const h = manager.run('t.host');
    const confirmed = opened.invocation.confirm();
    await tick();
    expect(manager.close()).toBe(false);
    expect(manager.cancel()).toBe(true);
    expect(await confirmed).toBeUndefined();
    expect(outcomes.map((o) => o.kind)).toEqual(['cancelled']);
    const id = manager.runs.value[0].id;
    expect(manager.cancel(id)).toBe(true);
    expect(await h).toMatchObject({ code: 'aborted' });
    expect(manager.runs.value).toEqual([]);
  });

  it('a transient run beside a commit', async () => {
    const { manager, write, log } = make([]);
    const commit = gated('t.commit', 'commit', write);
    const hover = gated('t.hover', 'transient', write);
    manager.register([commit.command, hover.command]);
    const c = manager.run('t.commit');
    const h = manager.run('t.hover');
    await tick();
    expect(log()).toEqual(['start t.commit', 'start t.hover']);
    hover.finish();
    expect(await h).toMatchObject({ ok: true });
    commit.finish();
    await c;
  });

  it('a history form confirmed while a commit runs is refused', async () => {
    const { manager, write, log, outcomes } = make([]);
    const commit = gated('t.commit', 'commit', write);
    const go: CommandDefinition<Ctx> = {
      id: 'history.go',
      title: 'Go to step…',
      category: 'History',
      effect: 'history',
      params: () => ({ step: PD.Numeric(0) }),
      defaults: () => ({ step: 1 }),
      run: () => {
        write('went');
        return {};
      },
    };
    manager.register([commit.command, go]);
    // Opened while the lane is free; a host's commit takes it; then the person confirms.
    const opened = manager.open('history.go');
    if (opened.kind !== 'form') throw new Error('expected a form');
    const c = manager.run('t.commit');
    await tick();
    await opened.invocation.confirm();
    expect(opened.invocation.state.value.error?.message).toBe('t.commit is still running.');
    expect(outcomes.at(-1)).toMatchObject({ kind: 'failed', message: 't.commit is still running.' });
    // Never queued: nothing waits behind the commit.
    expect(manager.runs.value.map((r) => r.command.id)).toEqual(['t.commit']);
    commit.finish();
    await c;
    expect(log()).toEqual(['start t.commit', 'end t.commit']);
  });

  it('a lane run asked for inside the running lane run is blocked, never a deadlock', async () => {
    const { manager, write } = make([]);
    const inner = gated('t.inner', 'commit', write);
    const view = gated('t.view', 'view', write);
    let nested: unknown;
    let besides: Promise<unknown> | undefined;
    const outer: CommandDefinition<Ctx> = {
      id: 't.outer',
      title: 'Outer',
      category: 'T',
      run: async (_a, _c, signal) => {
        // A lane run from inside: refused at once. A view run from inside runs beside.
        nested = await manager.run('t.inner', {}, { signal });
        besides = manager.run('t.view', {}, { signal });
        return { message: 'outer' };
      },
    };
    manager.register([outer, inner.command, view.command]);
    expect(await manager.run('t.outer')).toMatchObject({ ok: true });
    expect(nested).toMatchObject({ ok: false, code: 'blocked' });
    expect((nested as { message: string }).message).toContain('t.inner cannot run inside Outer');
    view.finish();
    expect(await besides).toMatchObject({ ok: true });
  });

  it('a queued form asks when again at its turn', async () => {
    const { manager, write, context, log } = make([]);
    const host = gated('t.host', 'commit', write);
    const menu: CommandDefinition<Ctx> = {
      id: 't.menu',
      title: 'Menu…',
      category: 'Test',
      when: (ctx) => (ctx.ready ? true : 'Not ready.'),
      params: () => ({ name: PD.Text('x') }),
      defaults: () => ({ name: 'x' }),
      run: () => {
        write('menu');
        return {};
      },
    };
    manager.register([host.command, menu]);
    const opened = manager.open('t.menu');
    if (opened.kind !== 'form') throw new Error('expected a form');
    const h = manager.run('t.host');
    const confirmed = opened.invocation.confirm();
    await tick();
    context.set({ ...context.value, ready: false });
    host.finish();
    await h;
    await confirmed;
    expect(opened.invocation.state.value.error?.message).toBe('Not ready.');
    expect(log()).toEqual(['start t.host', 'end t.host']);
  });

  it('a queued person’s run blocked at its turn says so on outcomes', async () => {
    const { manager, write, context, outcomes } = make([load]);
    const host = gated('t.host', 'commit', write);
    manager.register([host.command]);
    const h = manager.run('t.host', {}, { origin: 'person' });
    const queued = manager.run('data.load', { entry: 's-103' }, { origin: 'person' });
    await tick();
    context.set({ ...context.value, ready: false });
    host.finish();
    await h;
    expect(await queued).toEqual({ ok: false, code: 'blocked', message: 'Not ready.' });
    expect(outcomes.map((o) => o.kind)).toEqual(['done', 'blocked']);
  });
});

describe('args', () => {
  it('merge into groups and skip undefined, so a default is never lost', async () => {
    let got: unknown;
    const { manager } = make([
      {
        id: 't.view',
        title: 'View',
        category: 'T',
        params: () => ({
          name: PD.Text('a'),
          camera: PD.Group({ radius: PD.Numeric(5, { min: 0, max: 20 }), fov: PD.Numeric(45) }),
        }),
        run: (args) => {
          got = args;
          return {};
        },
      },
    ]);
    expect(await manager.run('t.view', { name: undefined, camera: { radius: 8 } })).toMatchObject({ ok: true });
    expect(got).toEqual({ name: 'a', camera: { radius: 8, fov: 45 } });
    expect(await manager.run('t.view', { camera: { radius: 30 } })).toMatchObject({
      code: 'invalid',
      field: 'camera.radius',
    });
  });
});

describe('args of every kind (EC-246)', () => {
  const kinds = {
    color: PD.Color(0xff0000 as never),
    position: PD.Vec3([0, 0, 0] as never, { min: -10, max: 10 }),
    range: PD.Interval([0, 1], { min: 0, max: 5 }),
    transform: PD.Mat4(new Array(16).fill(0) as never),
    theme: PD.MappedStatic('uniform', {
      uniform: PD.Group({ value: PD.Numeric(1, { min: 0, max: 1 }) }),
      scale: PD.Group({ steps: PD.Numeric(3, { min: 2, max: 9 }) }),
    }),
    size: PD.Conditioned(
      1,
      { small: PD.Numeric(1, { min: 0, max: 2 }), large: PD.Numeric(5, { min: 2, max: 10 }) },
      (v) => (v < 2 ? 'small' : 'large'),
      (v) => v,
    ),
    marks: PD.ObjectList({ label: PD.Text('a'), weight: PD.Numeric(1, { min: 0, max: 3 }) }, (e) => e.label),
    palette: PD.ColorList({ kind: 'interpolate', colors: [0x000000 as never, 0xffffff as never] }),
    grp: PD.Group({ n: PD.Numeric(1) }),
  };
  let got: Record<string, unknown> | undefined;
  const command: CommandDefinition<Ctx> = {
    id: 't.kinds',
    title: 'Kinds',
    category: 'T',
    params: () => kinds,
    run: (args) => {
      got = args as Record<string, unknown>;
      return {};
    },
  };

  it('values that fit run: colors, vectors, a mapped union, a conditioned value, lists', async () => {
    const { manager } = make([command]);
    const args = {
      color: 0x00ff00,
      position: [1, 2, 3],
      range: [1, 4],
      transform: new Array(16).fill(1),
      theme: { name: 'scale', params: { steps: 5 } },
      size: 7,
      marks: [{ label: 'x', weight: 2 }],
      palette: { kind: 'set', colors: [0x112233, [0x445566, 0.5]] },
    };
    expect(await manager.run('t.kinds', args)).toMatchObject({ ok: true });
    expect(got).toMatchObject(args);
  });

  it.each([
    ['a color out of range', { color: 0x1000000 }, 'color'],
    ['a color as text', { color: 'red' }, 'color'],
    ['a vector of two', { position: [1, 2] }, 'position'],
    ['a vector out of its range', { position: [1, 2, 30] }, 'position'],
    ['an interval out of its range', { range: [0, 9] }, 'range'],
    ['a matrix of the wrong size', { transform: [1, 0, 0, 1] }, 'transform'],
    ['a mapped name not among its options', { theme: { name: 'rainbow', params: {} } }, 'theme.name'],
    ["a mapped name's params out of range", { theme: { name: 'scale', params: { steps: 1 } } }, 'theme.params.steps'],
    ["a mapped param's unknown key", { theme: { name: 'uniform', params: { steps: 1 } } }, 'theme.params.steps'],
    ['a mapped value with an unknown key', { theme: { name: 'uniform', value: 1 } }, 'theme.value'],
    ['a conditioned value out of its condition', { size: 20 }, 'size'],
    ['a list that is not one', { marks: { label: 'x' } }, 'marks'],
    ["a list item's value out of range", { marks: [{ label: 'x', weight: 9 }] }, 'marks[0].weight'],
    ["a list item's unknown key", { marks: [{ label: 'x', colour: 1 }] }, 'marks[0].colour'],
    ['a color list of another kind', { palette: { kind: 'ramp', colors: [] } }, 'palette.kind'],
    ['a color list with a bad entry', { palette: { kind: 'set', colors: [0x112233, 'red'] } }, 'palette.colors[1]'],
    ['a group given a number', { grp: 5 }, 'grp'],
    ['a group given a list', { grp: [1] }, 'grp'],
  ])('%s is invalid, naming its field and what it takes (EC-246)', async (_title, args, field) => {
    const { manager } = make([command]);
    const r = await manager.run('t.kinds', args);
    expect(r).toMatchObject({ ok: false, code: 'invalid', field });
    expect(r.ok ? 0 : r.allowed?.length).toBeGreaterThan(0);
  });

  it("a mapped value without params takes its name's defaults; partial params merge over them", async () => {
    const { manager } = make([command]);
    await manager.run('t.kinds', { theme: { name: 'scale' } });
    expect(got?.theme).toEqual({ name: 'scale', params: { steps: 3 } });
    await manager.run('t.kinds', { theme: { params: {} } });
    expect(got?.theme).toEqual({ name: 'uniform', params: { value: 1 } });
    await manager.run('t.kinds', { theme: { name: 'scale', params: {} } });
    expect(got?.theme).toEqual({ name: 'scale', params: { steps: 3 } });
    expect(await manager.run('t.kinds', { theme: { params: { steps: 4 } } })).toMatchObject({
      code: 'invalid',
      field: 'theme.params.steps',
    });
  });
});
