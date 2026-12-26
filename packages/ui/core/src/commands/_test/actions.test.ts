/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { describe, expect, it, vi } from 'vitest';
import type { ActionNow } from '../../components/action/action.js';
import { CommandManager } from '../manager.js';
import type { CommandDefinition } from '../types.js';

// The manager as a source of actions (commands §7): what an action that names a command is, now and followed, and what
// a press on it does.

const setup = (extra: Partial<CommandDefinition<{ busy: boolean }>> = {}) => {
  const context = new State({ busy: false });
  const run = vi.fn((_args: unknown) => ({}));
  const manager = new CommandManager<{ busy: boolean }>({ context, formats: { get: () => undefined } });
  const off = manager.register([
    {
      id: 'view.reset',
      title: 'Reset camera',
      category: 'View',
      icon: 'refresh-cw',
      shortcut: { key: 'r', mod: true },
      when: (c) => (c.busy ? 'Busy.' : true),
      run,
      ...extra,
    },
  ]);
  const told: string[] = [];
  manager.outcomes.subscribe((o) => told.push(o.kind));
  return { manager, context, run, off, told };
};

describe('the manager as a source of actions', () => {
  it('gives the title, icon, key after the keymap, state and reason, under what the action gives', () => {
    const on = new State(false);
    const { manager, context } = setup({ on: () => on.asReadonly });
    const seen: (ActionNow | undefined)[] = [];
    const off = manager.follow({ command: 'view.reset' }, (now) => seen.push(now));
    expect(seen.at(-1)).toMatchObject({ label: 'Reset camera', icon: 'refresh-cw', keys: { key: 'r' }, on: false });
    on.set(true);
    manager.keymap.remap('view.reset', { key: 'x', alt: true });
    context.set({ busy: true });
    expect(seen.at(-1)).toMatchObject({ keys: { key: 'x', alt: true }, on: true, reason: 'Busy.' });
    expect(manager.resolve({ command: 'view.reset', label: 'Reset', icon: 'eye' })).toMatchObject({
      label: 'Reset',
      icon: 'eye',
    });
    expect(manager.resolve({ command: 'nope' })).toBeUndefined();
    off();
    expect([on.observed, context.observed]).toEqual([false, false]);
  });

  it('asks again as what its `when` reads outside the context changes', () => {
    const ready = new State(false);
    const { manager } = setup({ when: () => (ready.value ? true : 'Not yet.'), whenChanged: ready });
    const seen: (string | undefined)[] = [];
    const off = manager.follow({ command: 'view.reset' }, (now) => seen.push(now?.reason));
    ready.set(true);
    expect(seen).toEqual(['Not yet.', undefined]);
    off();
    expect(ready.observed).toBe(false);
  });

  it('is none while what its values name is not there (`offers`), the command’s other actions as they are', () => {
    const views = new State(['home']);
    const { manager } = setup({ offers: ({ view }) => views.value.includes(view as string), whenChanged: views });
    const seen: boolean[] = [];
    const off = manager.follow({ command: 'view.reset', values: { view: 'log' } }, (now) => seen.push(!!now));
    expect(manager.resolve({ command: 'view.reset', values: { view: 'home' } })).toBeDefined();
    expect([manager.offers('view.reset', { view: 'log' }), manager.offers('nope')]).toEqual([false, false]);
    views.set(['home', 'log']);
    expect(seen).toEqual([false, true]);
    off();
  });

  it('follows its registration: gone, then back', () => {
    const { manager, off } = setup();
    let now: ActionNow | undefined;
    manager.follow({ command: 'view.reset' }, (n) => (now = n));
    off();
    expect(now).toBeUndefined();
    manager.register([{ id: 'view.reset', title: 'Reset', category: 'View', run: () => ({}) }]);
    expect(now?.label).toBe('Reset');
  });
});

describe('a press on an action that names a command', () => {
  const settle = () => new Promise((r) => setTimeout(r));
  const amount = { kind: 'number', defaultValue: 2 } as const;

  it('runs with its values as the person, never asking what has a value', async () => {
    const { manager, run, told } = setup({ params: () => ({ amount }) });
    manager.resolve({ command: 'view.reset', values: { amount: 7 } })!.run!();
    manager.resolve({ command: 'view.reset' })!.run!();
    await settle();
    expect(run.mock.calls.map(([a]) => a)).toEqual([{ amount: 7 }, { amount: 2 }]);
    expect(manager.active.value).toBeUndefined();
    expect(told).toEqual(['done', 'done']);
  });

  it('opens its form where a value it needs is left, with those given', () => {
    const { manager, run } = setup({ params: () => ({ name: { kind: 'text', defaultValue: '' }, amount }) });
    manager.resolve({ command: 'view.reset', values: { amount: 7 } })!.run!();
    expect(manager.active.value?.values()).toMatchObject({ amount: 7 });
    expect(run).not.toHaveBeenCalled();
  });

  /** Two more commands that run until ended, in the lane: what ran, in order, and `end` for the one that runs. */
  const slow = (
    manager: CommandManager<{ busy: boolean }>,
    extra: Partial<CommandDefinition<{ busy: boolean }>> = {},
  ) => {
    const ran: string[] = [];
    let end!: (error?: Error) => void;
    const command = (id: string): CommandDefinition<{ busy: boolean }> => ({
      id,
      title: id.toUpperCase(),
      category: 'All',
      params: () => ({ amount }),
      run: (a) => {
        ran.push(`${id}${a.amount}`);
        return new Promise<object>((r, no) => (end = (e) => (e ? no(e) : r({}))));
      },
      ...extra,
    });
    manager.register([command('a'), command('b')]);
    const said: unknown[] = [];
    manager.outcomes.subscribe((o) => said.push([o.command.id, 'message' in o ? o.message : o.kind]));
    return { ran, said, end: async (e?: Error) => (end(e), settle()) };
  };

  it('waits its turn behind another, told as the person’s when it then fails, and is kept in the recents', async () => {
    const { manager } = setup();
    const { ran, said, end } = slow(manager);
    manager.press('a');
    manager.press('b');
    await settle();
    expect([ran, said]).toEqual([['a2'], []]);
    await end();
    expect(ran).toEqual(['a2', 'b2']);
    manager.press('a');
    await end();
    await end(new Error('No room.'));
    expect(said).toEqual([
      ['a', 'done'],
      ['b', 'done'],
      ['a', 'No room.'],
    ]);
    expect(manager.recents.value).toEqual(['b', 'a']);
  });

  it('again while it runs or waits with the same values is refused; with other values it waits', async () => {
    const { manager } = setup();
    const { ran, said, end } = slow(manager);
    manager.press('a');
    manager.press('a', { amount: 2 });
    manager.press('b');
    manager.press('b');
    manager.press('a', { amount: 3 });
    await settle();
    expect(said).toEqual([
      ['a', 'A is still running.'],
      ['b', 'B is still running.'],
    ]);
    await end();
    await end();
    await end();
    expect(ran).toEqual(['a2', 'b2', 'a3']);
    // over: it runs again
    manager.press('a');
    await settle();
    expect(ran.length).toBe(4);
    await end();
  });

  it('is refused as well while the same runs from its form, or waits for the edits before it', async () => {
    const { manager } = setup();
    const { ran, said, end } = slow(manager, { awaitsEdits: true });
    const form = manager.open('a', { values: { amount: 1 } });
    if (form.kind !== 'form') throw new Error(form.kind);
    void form.invocation.confirm();
    await settle();
    manager.press('a', { amount: 1 });
    expect(said).toEqual([['a', 'A is still running.']]);
    await end();
    const edit = manager.transactions.begin({ key: 'k', read: () => 1, send: async () => ({ ok: true }) } as never);
    manager.press('b');
    manager.press('b');
    expect(said.at(-1)).toEqual(['b', 'B is still running.']);
    expect(ran).toEqual(['a1']);
    await edit.commit();
    await settle();
    expect(ran).toEqual(['a1', 'b2']);
    await end();
  });

  it('while others load their parts, they all run; the same one is refused', async () => {
    const { manager } = setup();
    const ran: string[] = [];
    let release!: () => void;
    const loaded = new Promise<void>((r) => (release = r));
    // one that says what it takes, two that do not (§4.2.1)
    const stub = (id: string, params?: true) => {
      const c: CommandDefinition<{ busy: boolean }> = {
        id,
        title: id,
        category: 'All',
        ...(params ? { params: () => ({ amount }) } : {}),
        run: () => ({}),
      };
      c.load = async () => {
        await loaded;
        c.run = () => (ran.push(id), {});
        delete c.load;
      };
      return c;
    };
    const whole = { id: 'whole', title: 'Whole', category: 'All', run: () => (ran.push('whole'), {}) };
    manager.register([stub('says', true), stub('silent'), stub('mute'), whole]);
    const said: unknown[] = [];
    manager.outcomes.subscribe((o) => said.push('message' in o ? o.message : o.kind));
    for (const id of ['says', 'says', 'silent', 'silent', 'mute', 'whole']) manager.press(id);
    await settle();
    release();
    await settle();
    expect(ran.sort()).toEqual(['mute', 'says', 'silent', 'whole']);
    expect(said.filter((s) => s !== 'done')).toEqual(['says is still running.', 'silent is still running.']);
  });

  it('Undo is refused while something runs, never waits (§4.7)', async () => {
    const { manager, run } = setup({ effect: 'history' });
    const { said, end } = slow(manager);
    manager.press('a');
    manager.press('view.reset');
    await end();
    expect([said[0], run.mock.calls.length]).toEqual([['view.reset', 'A is still running.'], 0]);
  });

  /** An edit begun, its value set but unsent behind what holds the lane. */
  const edited = (manager: CommandManager<{ busy: boolean }>) => {
    const t = manager.transactions.begin<number>({
      key: 'k',
      read: new State(1),
      send: () => manager.run('b', { amount: 9 }),
    });
    t.update(9);
    return t;
  };

  it('Undo refused changes nothing, pressed or a host’s run: not the edit that waits, not an open form', async () => {
    const { manager, run } = setup({ effect: 'history' });
    const { ran, said, end } = slow(manager);
    const form = manager.open('b', { values: { amount: 5 } });
    void manager.run('a');
    const edit = edited(manager);
    await settle();
    manager.press('view.reset');
    // at once, waiting for nothing
    expect(said).toEqual([['view.reset', 'A is still running.']]);
    expect(await manager.run('view.reset')).toMatchObject({
      ok: false,
      code: 'blocked',
      message: 'A is still running.',
    });
    expect([edit.phase, edit.value, run.mock.calls.length]).toEqual(['open', 9, 0]);
    expect(manager.active.value).toBe(form.kind === 'form' && form.invocation);
    expect(manager.active.value?.values()).toMatchObject({ amount: 5 });
    await end();
    expect(ran).toEqual(['a2', 'b9']);
    await end();
  });

  it('Undo is refused after its wait too, when something new took the lane', async () => {
    const { manager, run } = setup({ effect: 'history' });
    const { said, end } = slow(manager);
    let back!: () => void;
    let sent = 0;
    const t = manager.transactions.begin<number>({
      key: 'k',
      read: new State(1),
      send: () => (sent++ ? new Promise((r) => (back = () => r({ ok: true }))) : Promise.resolve({ ok: true })),
    });
    t.update(9);
    await settle();
    manager.press('view.reset');
    await settle();
    void manager.run('a');
    back();
    await settle();
    expect([said, run.mock.calls.length]).toEqual([[['view.reset', 'A is still running.']], 0]);
    await end();
  });

  it('refused for its values, or a pick refused, leaves the open form', async () => {
    const { manager } = setup({ params: () => ({ amount }) });
    slow(manager);
    manager.register([{ id: 'no', title: 'No', category: 'All', when: () => 'Not now.', run: () => ({}) }]);
    const form = manager.open('b', { values: { amount: 5 } });
    if (form.kind !== 'form') throw new Error(form.kind);
    manager.press('view.reset', { amount: 'x' });
    manager.press('no');
    manager.open('no');
    await settle();
    expect(manager.active.value).toBe(form.invocation);
    expect(form.invocation.values()).toMatchObject({ amount: 5 });
  });

  it('with another file waits: what is no plain data is the same only as itself', async () => {
    const { manager } = setup();
    const ran: unknown[] = [];
    let end!: () => void;
    manager.register([
      {
        id: 'open',
        title: 'Open',
        category: 'File',
        params: () => ({ file: { kind: 'value', type: 'file', defaultValue: undefined } }) as never,
        run: (a) => (ran.push(a.file), new Promise<object>((r) => (end = () => r({})))),
      },
    ]);
    const said: string[] = [];
    manager.outcomes.subscribe((o) => said.push(o.kind));
    const [one, two] = [new File(['1'], '1.cif'), new File(['2'], '2.cif')];
    for (const file of [one, two, one]) manager.press('open', { file });
    await settle();
    end();
    await settle();
    end();
    await settle();
    expect([ran, said]).toEqual([
      [one, two],
      ['blocked', 'done', 'done'],
    ]);
    expect(ran[1]).toBe(two);
  });

  it('whose manager ends while it waits for the edits before it runs nothing', async () => {
    const { manager } = setup();
    const { ran } = slow(manager, { awaitsEdits: true });
    manager.transactions.begin({ key: 'k', read: new State(1), send: async () => ({ ok: true }) });
    const outcome = manager.run('a');
    manager.press('b');
    await settle();
    manager.retire();
    expect(await outcome).toMatchObject({ ok: false, code: 'aborted' });
    await settle();
    expect(ran).toEqual([]);
  });

  it('beside the lane, runs each time, also while a form’s run goes on (§4.7)', async () => {
    const { manager, run } = setup({ effect: 'view' });
    let end!: () => void;
    manager.register([
      {
        id: 'load',
        title: 'Load',
        category: 'File',
        params: () => ({ amount }),
        run: () => new Promise<object>((r) => (end = () => r({}))),
      },
    ]);
    const form = manager.open('load', { values: { amount: 1 } });
    if (form.kind !== 'form') throw new Error(form.kind);
    void form.invocation.confirm();
    await settle();
    manager.press('view.reset');
    manager.press('view.reset');
    await settle();
    expect(run).toHaveBeenCalledTimes(2);
    expect(manager.active.value).toBe(form.invocation);
    end();
    await settle();
  });

  it('with a value the command refuses is told, never asked in a form; a default it refuses is asked for', async () => {
    const { manager, run } = setup({
      params: () => ({ amount }),
      check: (a) => (Number(a.amount) < 5 ? { message: 'Too few.', code: 'few', field: 'amount' } : undefined),
    });
    const said: unknown[] = [];
    manager.outcomes.subscribe((o) => said.push('message' in o ? o.message : o.kind));
    manager.press('view.reset', { amount: 1 });
    manager.press('view.reset', { amount: 'x' });
    await settle();
    expect([run.mock.calls.length, manager.active.value, said[0], said.length]).toEqual([0, undefined, 'Too few.', 2]);
    manager.press('view.reset');
    expect(manager.active.value).toBeDefined();
  });

  it('that cannot run is said, whatever was shown', async () => {
    const { manager, context, run, told } = setup();
    const { run: press } = manager.resolve({ command: 'view.reset' })!;
    context.set({ busy: true });
    press!();
    await settle();
    expect([run.mock.calls.length, told]).toEqual([0, ['blocked']]);
  });
});
