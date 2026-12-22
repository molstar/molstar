/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Who is told of a run (commands §4.10): a person's always, whatever started it; a host's or a script's its caller only.

import { State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { describe, expect, it } from 'vitest';
import { commandItem } from '../items.js';
import { CommandManager } from '../manager.js';
import type { CommandDefinition, CommandRunOptions } from '../types.js';

type Ctx = object;
const person: CommandRunOptions = { origin: 'person' };

function setup() {
  const manager = new CommandManager<Ctx>({
    context: new State<Ctx>({}).asReadonly,
    formats: { get: () => undefined },
  });
  const c = (id: string, more: Partial<CommandDefinition<Ctx>> = {}): CommandDefinition<Ctx> => ({
    id,
    title: id,
    category: 'All',
    run: () => ({}),
    ...more,
  });
  manager.register([
    c('ok', { dryRun: () => 1 }),
    c('no', { when: () => 'Not now.', shortcut: { key: 'n', mod: true } }),
    c('takes', { params: () => ({ n: PD.Numeric(1, { min: 0, max: 5 }) }), ask: false }),
    c('checks', { check: () => 'It is taken.' }),
    c('throws', {
      run: () => {
        throw new Error('It broke.');
      },
    }),
    c('undo', { effect: 'history' }),
    c('long', {
      run: (_a, _c, signal) => new Promise((_, no) => signal.addEventListener('abort', () => no(new Error()))),
    }),
  ]);
  const told: string[] = [];
  manager.outcomes.subscribe((o) => {
    const message = 'message' in o ? ` ${o.message}` : '';
    const code = o.kind === 'failed' && o.code ? ` (${o.code})` : '';
    told.push(`${o.command.title} ${o.kind}${code}${message}${'open' in o && o.open ? ' [shown]' : ''}`);
  });
  return { manager, told };
}

describe('who is told of a run (commands §4.10)', () => {
  /** Every way a run ends: what is run, with what. */
  const ends: [id: string, args: object, told: string][] = [
    ['ok', {}, 'ok done'],
    ['throws', {}, 'throws failed It broke.'],
    ['no', {}, 'no blocked Not now.'],
    ['takes', { n: 9 }, 'takes failed (invalid) "n" takes a number in 0–5.'],
    ['checks', {}, 'checks failed (invalid) It is taken.'],
  ];

  it('a person’s `run` is told once, however it ends, refused before it started included', async () => {
    for (const [id, args, says] of ends) {
      const { manager, told } = setup();
      await manager.run(id, args, person);
      expect(told, id).toEqual([says]);
    }
    const { manager, told } = setup();
    await manager.run('ok', {}, { ...person, signal: AbortSignal.abort() });
    expect(told).toEqual(['ok cancelled']);
  });

  it('a host’s or a script’s only returns its outcome', async () => {
    const { manager, told } = setup();
    for (const options of [{}, { origin: 'script' }]) {
      for (const [id, args] of ends) expect(typeof (await manager.run(id, args, options)).ok).toBe('boolean');
      await manager.group('Several', async (s) => s.run('ok'), undefined, options);
      await manager.group('Several', async (s) => s.run('throws'), undefined, options);
    }
    expect(told).toEqual([]);
  });

  it('picked (a row, a button, a key), the same is told; where it was asked may show it', async () => {
    for (const [id, args, says] of ends) {
      const { manager, told } = setup();
      const r = manager.open(id, { values: args as never });
      if (r.kind === 'ran') await r.result;
      expect(told, id).toEqual([says]);
    }
    const { manager, told } = setup();
    manager.open('no', { shows: true });
    commandItem(manager, 'no')!.run();
    commandItem(manager, 'no', { onBlocked: () => {} })!.run();
    const key = { key: 'n', ctrlKey: true, metaKey: false, altKey: false, shiftKey: false };
    manager.handleKey(key, false);
    manager.handleKey({ ...key, repeat: true }, false);
    const said = 'no blocked Not now.';
    expect(told).toEqual([`${said} [shown]`, said, `${said} [shown]`, said]);
  });

  it('refused by the lane, or at its turn: told', async () => {
    const { manager, told } = setup();
    const long = manager.run('long', {}, person);
    await manager.run('undo', {}, person);
    manager.open('ok');
    expect(told).toEqual(['undo blocked long is still running.', 'ok blocked long is still running.']);
    manager.cancel();
    await long;
    expect(told.at(-1)).toBe('long cancelled');
  });

  it('a person’s group is told as one; not its runs, a dry run, a quiet run, an unknown id', async () => {
    const { manager, told } = setup();
    await manager.group('Several', async (s) => s.run('ok'), undefined, person);
    await manager.group('Several', async (s) => s.run('no'), undefined, person);
    expect(told).toEqual(['Several done', 'Several failed Not now.']);
    await manager.run('ok', {}, { ...person, dryRun: true });
    await manager.run('no', {}, { ...person, quiet: true });
    await manager.run('nope', {}, person);
    manager.open('nope');
    expect(told.length).toBe(2);
  });
});
