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

  it('that cannot run is said, whatever was shown', async () => {
    const { manager, context, run, told } = setup();
    const { run: press } = manager.resolve({ command: 'view.reset' })!;
    context.set({ busy: true });
    press!();
    await settle();
    expect([run.mock.calls.length, told]).toEqual([0, ['blocked']]);
  });
});
