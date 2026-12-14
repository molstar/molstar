/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CommandManager } from '../manager.js';
import type { CommandDefinition, CommandOutcome } from '../types.js';

// A held key's repeats run a command that `repeats`, one run at a time (commands §6.1).

const tick = () => new Promise((r) => setTimeout(r, 0));
const press = { key: 'ArrowUp' };
const held = { ...press, repeat: true };

function setup(more: Partial<CommandDefinition<object>>) {
  const m = new CommandManager<object>({
    context: new State<object>({}).asReadonly,
    formats: { get: () => undefined },
  });
  const ends: (() => void)[] = [];
  const outcomes: CommandOutcome<object>['kind'][] = [];
  m.outcomes.subscribe((o) => outcomes.push(o.kind));
  m.register([
    {
      id: 'nudge',
      title: 'Nudge up',
      category: 'Move',
      shortcut: { key: 'ArrowUp' },
      run: () => new Promise((r) => ends.push(() => r({}))),
      ...more,
    },
  ]);
  return { m, ends, outcomes };
}

describe('a held key', () => {
  it('runs a command that `repeats` at each repeat, dropped while its run before is in flight', async () => {
    const { m, ends } = setup({ repeats: true });
    expect(m.handleKey(press, false)).toBe(true);
    // in flight: the key is taken, nothing runs or queues
    expect([m.handleKey(held, false), m.handleKey(held, false)]).toEqual([true, true]);
    expect([ends.length, m.runs.value.length]).toEqual([1, 1]);
    for (let i = 2; i < 5; i++) {
      ends[ends.length - 1]();
      await tick();
      expect(m.handleKey(held, false)).toBe(true);
      expect(ends.length).toBe(i);
    }
  });

  it('runs every other command once, and opens a form once', () => {
    const once = setup({});
    once.m.handleKey(press, false);
    once.ends[0]?.();
    expect(once.m.handleKey(held, false)).toBe(false);
    expect(once.ends.length).toBe(1);
    const form = setup({ repeats: true, params: () => ({ by: PD.Text('') }) });
    form.m.handleKey(press, false);
    const open = form.m.active.value;
    expect(form.m.handleKey(held, false)).toBe(false);
    expect(form.m.active.value).toBe(open);
  });

  it('a chord refused is said at the press, not at its repeats', () => {
    const { m, outcomes } = setup({ repeats: true, shortcut: { key: 'z', mod: true }, when: () => 'Nothing to undo.' });
    const z = { key: 'z', ctrlKey: true };
    expect([m.handleKey(z, false), m.handleKey({ ...z, repeat: true }, false)]).toEqual([true, true]);
    expect(outcomes).toEqual(['blocked']);
  });
});
