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
import { paramField } from '../../forms/param-fields.js';

type Ctx = object;
const person: CommandRunOptions = { origin: 'person' };

function setup() {
  const manager = new CommandManager<Ctx>({
    readParam: paramField,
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
  it('a group whose run is refused is told so once, with its code; one whose run ran and failed has none', async () => {
    const steps: [id: string, args: object, told: string][] = [
      ['no', {}, 'All blocked Not now.'],
      ['takes', { n: 9 }, 'All failed (invalid) "n" takes a number in 0–5.'],
      ['gone', {}, 'All failed (not-found) No command "gone".'],
      ['throws', {}, 'All failed It broke.'],
    ];
    for (const [id, args, says] of steps) {
      const { manager, told } = setup();
      const work = async (scope: { run(id: string, args: object): Promise<{ ok: boolean; message?: string }> }) => {
        const r = await scope.run(id, args);
        if (!r.ok) throw new Error(r.message);
      };
      await manager.group('All', work as never, undefined, person);
      expect(told, id).toEqual([says]);
    }
    const { manager, told } = setup();
    await manager.group('All', () => Promise.reject(new Error('Its own.')), undefined, person);
    expect(told).toEqual(['All failed (failed) Its own.']);
  });

  it('a drag whose runs are refused is told once, whatever its values; the next drag again', async () => {
    const { manager, told } = setup();
    const send = async (gesture: string) => {
      for (const n of [9, 10, 11]) await manager.run('takes', { n }, { ...person, gesture });
      for (let i = 0; i < 3; i++) await manager.run('no', {}, { ...person, gesture });
    };
    await send('drag 1');
    expect(told).toEqual(['takes failed (invalid) "n" takes a number in 0–5.', 'no blocked Not now.']);
    manager.endGesture('drag 1');
    await send('drag 1');
    await send('drag 2');
    expect(told).toHaveLength(6);
  });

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
    expect(told).toEqual(['Several done', 'Several blocked Not now.']);
    await manager.run('ok', {}, { ...person, dryRun: true });
    await manager.run('no', {}, { ...person, quiet: true });
    await manager.run('nope', {}, person);
    manager.open('nope');
    expect(told.length).toBe(2);
  });
});
