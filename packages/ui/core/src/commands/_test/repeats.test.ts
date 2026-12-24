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
import { paramField } from '../../forms/param-fields.js';

// A held key's repeats run a command that `repeats`, one run at a time (commands §6.1).

const tick = () => new Promise((r) => setTimeout(r, 0));
const press = { key: 'ArrowUp' };
const held = { ...press, repeat: true };

function setup(more: Partial<CommandDefinition<object>>) {
  const context = new State<object>({});
  const m = new CommandManager<object>({
    readParam: paramField,
    context: context.asReadonly,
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
  return { m, context, ends, outcomes };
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

  it('keeps its key while its run is in flight, though its `when` refuses meanwhile, and a nearer one’s `yields`', async () => {
    const when = (c: object) => ('moving' in c ? 'Moving.' : true);
    for (const more of [undefined, { context: 'move', yields: true }]) {
      const { m, context, ends, outcomes } = setup({ repeats: true, when, ...more });
      let other = 0;
      // one its key would be handed to, which may run beside the first
      const others: CommandDefinition<object>[] = [
        {
          id: 'other',
          title: 'Other',
          category: 'Move',
          shortcut: { key: 'ArrowUp' },
          effect: 'read',
          repeats: true,
          run: () => (other++, {}),
        },
      ];
      if (more) m.register(others);
      m.contexts.register([{ id: 'move', title: 'Move' }]);
      m.contexts.enter('move');
      expect(m.handleKey(press, false)).toBe(true);
      context.set({ moving: true });
      expect([m.handleKey(held, false), m.handleKey(held, false)]).toEqual([true, true]);
      expect([ends.length, other, outcomes]).toEqual([1, 0, []]);
      context.set({});
      ends[0]();
      await tick();
      expect(m.handleKey(held, false)).toBe(true);
      expect([ends.length, other]).toEqual([2, 0]);
    }
  });

  it('is its press’s command only: a modifier let go, or a press another took, runs nothing', async () => {
    const { m } = setup({ shortcut: { key: 'ArrowUp' } });
    const ran: string[] = [];
    const cmd = (id: string, shortcut: object) => ({
      id,
      title: id,
      category: 'Edit',
      shortcut: shortcut as never,
      repeats: true,
      run: () => (ran.push(id), {}),
    });
    m.register([cmd('undo', { key: 'z', mod: true }), cmd('zoom', { key: 'z' })]);
    const z = { key: 'z', code: 'KeyZ' };
    m.handleKey({ ...z, ctrlKey: true }, false);
    await tick();
    m.handleKey({ ...z, ctrlKey: true, repeat: true }, false);
    await tick();
    expect(m.handleKey({ ...z, repeat: true }, false)).toBe(false);
    expect(ran).toEqual(['undo', 'undo']);
    // a press a part of the page took: its repeats are not the command's, though the key was its before
    m.handleKey({ ...z, ctrlKey: true, defaultPrevented: true }, false);
    expect(m.handleKey({ ...z, ctrlKey: true, repeat: true }, false)).toBe(false);
    expect(ran).toEqual(['undo', 'undo']);
    // its own press, then its repeats
    m.handleKey(z, false);
    await tick();
    expect(m.handleKey({ ...z, repeat: true }, false)).toBe(true);
    expect(ran).toEqual(['undo', 'undo', 'zoom', 'zoom']);
  });
});
