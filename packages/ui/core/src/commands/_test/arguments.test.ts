/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// One set of arguments for every way into a command (commands §2.5).

import { describe, expect, it, vi } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { State } from '@molstar/core/reactive';
import { defaultOf } from '../fields.js';
import type { CommandInvocation } from '../invocation.js';
import { CommandManager, type OpenOptions } from '../manager.js';
import type { CommandDefinition, CommandOutcome } from '../types.js';
import { paramField } from '../../forms/param-fields.js';

interface Ctx {
  picked: string;
}

/** A command that takes a param of every sort the menu treats apart, and keeps what its runs got. */
function setup(more: Partial<CommandDefinition<Ctx>> = {}) {
  const context = new State<Ctx>({ picked: 'ref:a' });
  const ran: object[] = [];
  const previewed: unknown[] = [];
  const manager = new CommandManager<Ctx>({
    readParam: paramField,
    context: context.asReadonly,
    browseDelay: 0,
    preview: { set: (p) => previewed.push(p), clear: () => {} },
    formats: {
      get: (name) =>
        name === 'item'
          ? {
              check: (v) =>
                v.startsWith('ref:')
                  ? { ok: true, value: v }
                  : v === 'Plot B'
                    ? { ok: true, value: 'ref:b' }
                    : { ok: false, message: `No item "${v}".`, notFound: true },
              complete: () => [],
            }
          : undefined,
    },
  });
  manager.registerGroups([
    {
      id: 'draw',
      title: 'Draw',
      shared: {
        name: 'mode',
        title: 'Mode',
        options: [
          ['add', 'Add'],
          ['replace', 'Replace'],
        ],
        default: 'replace',
      },
    },
  ]);
  const command: CommandDefinition<Ctx> = {
    id: 'draw.mark',
    title: 'Mark',
    category: 'Draw',
    group: 'draw',
    primary: ['size'],
    fields: { item: { format: 'item' } },
    params: () => ({
      item: PD.Text(''),
      size: PD.Numeric(1, { min: 1, max: 10 }),
      mode: PD.Select('add', PD.arrayToOptions(['add', 'replace'])),
      note: PD.Optional(PD.Text('')) as PD.Any,
      style: PD.Group({ width: PD.Numeric(2), dash: PD.Boolean(false) }),
      theme: PD.MappedStatic('flat', {
        flat: PD.Group({ value: PD.Numeric(5) }),
        ramp: PD.Group({ steps: PD.Numeric(3), log: PD.Boolean(true) }),
      }),
    }),
    defaults: (ctx) => ({ item: ctx.picked }),
    presets: () => [{ id: 'wide', title: 'wide', values: { size: 3, style: { width: 9 }, theme: { name: 'ramp' } } }],
    preview: (args) => args,
    run: (args) => {
      ran.push(args);
      return {};
    },
    ...more,
  };
  manager.register([command]);
  return { manager, context, ran, previewed, command };
}

/** What a run gets by each way in that takes `how`: the form, a run at once, a button, a host, a dry run. */
async function everyWay(how: OpenOptions, given: object, more: Partial<CommandDefinition<Ctx>> = {}) {
  const got: Record<string, object | undefined> = {};
  const form = setup(more);
  const opened = form.manager.open('draw.mark', how);
  if (opened.kind !== 'form') throw new Error('expected a form');
  // what it asks for, taken as shown
  const { missing, takes } = opened.invocation.state.value;
  for (const name of missing) opened.invocation.set(name, defaultOf(takes[name]));
  await opened.invocation.confirm();
  got.form = form.ran[0];
  const once = setup({ ...more, ask: false });
  const r = once.manager.open('draw.mark', how);
  if (r.kind !== 'ran') throw new Error('expected a run');
  await r.result;
  got.once = once.ran[0];
  if (!how.preset) {
    const button = setup({ ...more, ask: false });
    button.manager.resolve({ command: 'draw.mark', values: how.values ?? {} })!.run!();
    await vi.waitFor(() => expect(button.ran.length).toBe(1));
    got.button = button.ran[0];
  }
  const host = setup(more);
  await host.manager.run('draw.mark', given);
  got.host = host.ran[0];
  const dry = setup({ ...more, dryRun: (args) => args });
  const d = await dry.manager.run('draw.mark', given, { dryRun: true });
  got.dry = d.ok ? (d.value as object) : undefined;
  return got;
}

const base = {
  item: 'ref:a',
  size: 1,
  mode: 'replace',
  style: { width: 2, dash: false },
  theme: { name: 'flat', params: { value: 5 } },
};
const same = (got: Record<string, object | undefined>, want: object) => {
  for (const [way, args] of Object.entries(got)) expect(args, way).toEqual(want);
};

describe('the same arguments, whatever the way in (commands §2.5)', () => {
  it('nothing given: its defaults, its group’s shared value, the params’ defaults', async () => {
    same(await everyWay({}, {}), base);
  });

  it('values for what the sentence does not hold: an option, a part of a group, a mapped name', async () => {
    const values = { size: 3, note: 'x', mode: 'add', style: { width: 9 }, theme: { name: 'ramp' } };
    same(await everyWay({ values }, values), {
      ...base,
      size: 3,
      note: 'x',
      mode: 'add',
      style: { width: 9, dash: false },
      theme: { name: 'ramp', params: { steps: 3, log: true } },
    });
  });

  it('a preset’s values, as when a host gives them', async () => {
    const values = { size: 3, style: { width: 9 }, theme: { name: 'ramp' } };
    same(await everyWay({ preset: 'wide' }, values), {
      ...base,
      size: 3,
      style: { width: 9, dash: false },
      theme: { name: 'ramp', params: { steps: 3, log: true } },
    });
  });

  it('a value a format reads is what the format makes of it (an item’s name its ref)', async () => {
    same(await everyWay({ values: { item: 'Plot B' } }, { item: 'Plot B' }), { ...base, item: 'ref:b' });
  });

  it('a value left undefined keeps the default', async () => {
    const values = { item: undefined, size: undefined };
    same(await everyWay({ values }, values), base);
    // also where the command declares no params
    const { manager, ran } = setup({ params: undefined, fields: undefined, group: undefined });
    await manager.run('draw.mark', { item: undefined });
    expect(ran).toEqual([{ item: 'ref:a' }]);
  });

  it('params that follow the values follow the defaults and the given values alike', async () => {
    const more: Partial<CommandDefinition<Ctx>> = {
      group: undefined,
      fields: undefined,
      primary: undefined,
      reshapes: ['kind'],
      defaults: () => ({ kind: 'text' }),
      presets: undefined,
      params: (_ctx, values) => ({
        kind: PD.Select('line', PD.arrayToOptions(['line', 'text'])),
        ...(values.kind === 'text' ? { words: PD.Text('none') } : { width: PD.Numeric(1) }),
      }),
    };
    same(await everyWay({ values: { words: 'hello' } }, { words: 'hello' }, more), { kind: 'text', words: 'hello' });
  });

  it('a preview shows what the run would get', async () => {
    const { manager, previewed } = setup({ ask: false });
    manager.browse('draw.mark', { size: 4 });
    await vi.waitFor(() => expect(previewed.length).toBe(1));
    expect(previewed[0]).toEqual({ ...base, size: 4 });
  });
});

describe('what it takes, apart from whether the menu asks (commands §2.1)', () => {
  it('`ask: false`: picked or keyed, it runs at once, held to its params; a tail opens nothing', async () => {
    const { manager, ran } = setup({ ask: false, shortcut: { key: 'm' }, repeats: true, alias: 'mark it' });
    const outcomes: CommandOutcome<Ctx>[] = [];
    manager.outcomes.subscribe((o) => outcomes.push(o));
    const key = { key: 'm', ctrlKey: false, metaKey: false, altKey: false, shiftKey: false };
    expect(manager.handleKey(key)).toBe(true);
    await vi.waitFor(() => expect(ran.length).toBe(1));
    expect(manager.active.value).toBeUndefined();
    await new Promise((f) => setTimeout(f, 0));
    // held, it repeats
    expect(manager.handleKey({ ...key, repeat: true })).toBe(true);
    await vi.waitFor(() => expect(ran.length).toBe(2));
    expect(manager.query('mark it now').direct).toBeUndefined();
    // a value that does not fit stops the run, said as a host is told
    const r = manager.open('draw.mark', { values: { size: 99 } });
    expect(r.kind === 'ran' && (await r.result)).toBeUndefined();
    expect(outcomes.at(-1)).toMatchObject({ kind: 'failed', message: '"size" takes a number in 1–10.' });
    expect(await manager.run('draw.mark', { size: 99 })).toMatchObject({ code: 'invalid', field: 'size' });
    expect(ran.length).toBe(2);
  });

  it('a form leaves out what does not fit, and asks', () => {
    const { manager } = setup({ primary: ['size', 'note'] });
    const r = manager.open('draw.mark', { values: { size: 99, nope: 1, note: 'x' } });
    if (r.kind !== 'form') throw new Error('expected a form');
    expect(r.invocation.values()).toEqual({ item: 'ref:a', size: undefined, note: 'x', mode: 'replace' });
  });
});

describe('what a menu was opened for is offered to every command in it (commands §5.1)', () => {
  it('taken where a command takes it, left out where it does not, under what is given', async () => {
    const { manager, ran } = setup({ ask: false });
    const offered = { item: 'ref:c', size: 99, other: true };
    for (const how of [{ offered }, { offered, values: { item: 'ref:d' } }]) {
      const r = manager.open('draw.mark', how);
      if (r.kind === 'ran') await r.result;
    }
    expect(ran).toEqual([
      { ...base, item: 'ref:c' },
      { ...base, item: 'ref:d' },
    ]);
  });

  it('one that takes nothing is offered nothing; what is given to it is its own', async () => {
    const { manager, ran } = setup({ ask: false, params: undefined, defaults: undefined });
    for (const how of [{ offered: { item: 'ref:c' } }, { offered: { item: 'ref:c' }, values: { size: 2 } }]) {
      const r = manager.open('draw.mark', how);
      if (r.kind === 'ran') await r.result;
    }
    // its group's shared value is its own
    expect(ran).toEqual([{ mode: 'replace' }, { mode: 'replace', size: 2 }]);
  });

  it('one that does not fit leaves the default', async () => {
    const { manager, ran } = setup({ ask: false });
    const r = manager.open('draw.mark', { offered: { item: 5, style: undefined } as never });
    if (r.kind === 'ran') await r.result;
    expect(ran).toEqual([base]);
  });

  it('whether it can run is judged with it: in the lists, at the open, at the run, as the form’s values change', async () => {
    const { manager, ran } = setup({
      primary: ['item'],
      when: (_ctx, given) => (given?.item === 'ref:locked' ? 'It is locked.' : true),
    });
    const command = manager.get('draw.mark')!;
    const offered = { item: 'ref:locked' };
    const hit = (o?: object) => [
      manager.query('mark', o as never).matches[0].blocked,
      manager.children('draw', o as never).commands[0].blocked,
      manager.blocked(command, o as never),
    ];
    expect(hit()).toEqual([undefined, undefined, undefined]);
    expect(hit(offered)).toEqual(['It is locked.', 'It is locked.', 'It is locked.']);
    expect(manager.open('draw.mark', { offered })).toEqual({ kind: 'blocked', reason: 'It is locked.' });
    expect(manager.describe('draw.mark', offered)).toEqual({ available: false, reason: 'It is locked.' });
    expect(await manager.run('draw.mark', offered)).toMatchObject({ code: 'blocked' });
    const r = manager.open('draw.mark');
    if (r.kind !== 'form') throw new Error('expected a form');
    r.invocation.set('item', 'ref:locked');
    expect(r.invocation.state.value.blocked).toBe('It is locked.');
    r.invocation.set('item', 'ref:a');
    expect(r.invocation.state.value.blocked).toBeUndefined();
    expect(ran).toEqual([]);
  });
});

describe('what waits before a run (commands §4.8)', () => {
  it('a form’s run that awaits edits waits for the open ones, as a host’s does', async () => {
    const { manager, ran } = setup({ awaitsEdits: true });
    const t = manager.transactions.begin({ key: 'k', read: () => 1, send: async () => ({ ok: true }) } as never);
    const r = manager.open('draw.mark', { values: { size: 2 } });
    if (r.kind !== 'form') throw new Error('expected a form');
    const done = r.invocation.confirm();
    await new Promise((f) => setTimeout(f, 0));
    expect(ran).toEqual([]);
    // in flight meanwhile: not closed, not replaced
    expect(manager.close()).toBe(false);
    expect(manager.open('draw.mark').kind).toBe('blocked');
    t.commit();
    await done;
    expect(ran.length).toBe(1);
  });

  it('cancelled while it waits, it never runs', async () => {
    const { manager, ran } = setup({ awaitsEdits: true });
    const t = manager.transactions.begin({ key: 'k', read: () => 1, send: async () => ({ ok: true }) } as never);
    const r = manager.open('draw.mark', { values: { size: 2 } });
    if (r.kind !== 'form') throw new Error('expected a form');
    const done = r.invocation.confirm();
    expect(manager.cancel()).toBe(true);
    t.commit();
    await done;
    expect(ran).toEqual([]);
    expect(manager.active.value).toBeUndefined();
  });
});

describe('a required argument', () => {
  const example = {
    url: PD.Text('example', { isRequired: true, description: 'Where it is.' }),
    n: PD.Optional(PD.Numeric(1)) as PD.Any,
  };

  it('is asked of what was given, never filled with the default; a form starts with it and sends it', async () => {
    const run = vi.fn(async () => ({}));
    const make = (more: Partial<CommandDefinition<Ctx>> = {}) => {
      const context = new State<Ctx>({ picked: 'ref:a' });
      const manager = new CommandManager<Ctx>({ readParam: paramField, context: context.asReadonly });
      manager.register([{ id: 'get', title: 'Get', category: 'T', params: () => example, run, ...more }]);
      return manager;
    };
    const manager = make();
    expect(await manager.run('get', { n: 2 })).toMatchObject({
      ok: false,
      code: 'invalid',
      field: 'url',
      message: '"url" is required: Where it is.',
    });
    expect(run).not.toHaveBeenCalled();
    expect(manager.catalogue()[0].arguments).toMatchObject([
      { name: 'url', required: true },
      { name: 'n', optional: true },
    ]);
    expect(await manager.run('get', { url: 'x' })).toMatchObject({ ok: true });
    const opened = manager.open('get') as { kind: string; invocation: CommandInvocation<Ctx> };
    expect(opened.kind).toBe('form');
    expect(opened.invocation.args()).toEqual({ url: 'example' });
    expect(opened.invocation.state.value).toMatchObject({ field: 'url', missing: [] });
    opened.invocation.type('mine');
    await opened.invocation.enter();
    expect(run).toHaveBeenLastCalledWith({ url: 'mine' }, expect.anything(), expect.anything(), expect.anything());
    // the command's own `defaults` are a value it starts with, not a suggestion
    const own = make({ defaults: () => ({ url: 'mine' }) });
    expect(await own.run('get')).toMatchObject({ ok: true });
    expect(own.catalogue()[0].arguments[0]).toMatchObject({ value: 'mine' });
  });
});
