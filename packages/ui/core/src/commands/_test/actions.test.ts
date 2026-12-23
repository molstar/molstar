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
    await settle();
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

  it('is a pick: kept in the recents; again while a slow one runs, refused, not run twice', async () => {
    let end!: () => void;
    const slow = vi.fn(() => new Promise<object>((r) => (end = () => r({}))));
    const { manager, told } = setup({ run: slow, params: () => ({ amount }) });
    const { run: press } = manager.resolve({ command: 'view.reset' })!;
    press!();
    await settle();
    press!();
    await settle();
    expect(told).toEqual(['blocked']);
    end();
    await settle();
    expect([slow.mock.calls.length, told]).toEqual([1, ['blocked', 'done']]);
    expect(manager.recents.value).toEqual(['view.reset']);
  });

  it('beside the lane, runs while a form’s run goes on, as a view command does (§4.7)', async () => {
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
    await settle();
    expect(run).toHaveBeenCalledTimes(1);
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
