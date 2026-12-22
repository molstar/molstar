/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A stub's every way in (commands §4.2.1): it loads its part first, then goes on as the whole command does.

import { State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { describe, expect, it, vi } from 'vitest';
import { commandItem } from '../items.js';
import { CommandManager, type OpenResult } from '../manager.js';
import type { CommandArgs, CommandDefinition } from '../types.js';

type Ctx = { item: string };
type Def = CommandDefinition<Ctx>;

/** A command that asks for what it takes, and its stub, which does not say it: a proxy's shape, whole once loaded. */
function setup(how: { stub?: Partial<Def>; whole?: Partial<Def>; fail?: Error } = {}) {
  const ran: CommandArgs[] = [];
  const whole: Partial<Def> = {
    params: () => ({ item: PD.Text(''), size: PD.Numeric(3, { min: 1, max: 9 }) }),
    defaults: (ctx) => ({ item: ctx.item }),
    check: (args) => (args.item === 'ref:bad' ? 'It is bad.' : undefined),
    run: (args) => {
      ran.push(args);
      return {};
    },
    ...how.whole,
  };
  let release!: () => void;
  const gate = new Promise<void>((r) => (release = r));
  const command: Def = {
    id: 'show.membrane',
    title: 'Show the membrane…',
    category: 'Show',
    shortcut: { key: 'm', mod: true },
    effect: 'view',
    run: () => ({}),
    ...how.stub,
  };
  const load = vi.fn(async () => {
    await gate;
    if (how.fail) throw how.fail;
    Object.assign(command, whole);
    delete command.load;
  });
  command.load = load;
  const manager = new CommandManager<Ctx>({
    context: new State<Ctx>({ item: 'ref:a' }).asReadonly,
    formats: { get: () => undefined },
  });
  manager.register([command]);
  const told: string[] = [];
  manager.outcomes.subscribe((o) => told.push(`${o.kind}${o.kind === 'failed' && o.code ? ` (${o.code})` : ''}`));
  return { manager, ran, load, release, told };
}

const settled = async (r: OpenResult<Ctx>) => (r.kind === 'loading' ? r.result : r);
const press = { key: 'm', code: 'KeyM', ctrlKey: true, metaKey: false, shiftKey: false, altKey: false } as never;

describe('a stub that does not say what it takes (commands §4.2.1)', () => {
  it('its first pick asks for the same, filled in the same, as its second', async () => {
    const { manager, load, release, ran } = setup();
    release();
    const ask = async () => {
      const r = await settled(manager.open('show.membrane', { offered: { size: 5, other: 1 } }));
      if (r.kind !== 'form') throw new Error(r.kind);
      expect(manager.active.value).toBe(r.invocation);
      const args = r.invocation.args();
      manager.close();
      return args;
    };
    const first = await ask();
    expect(first).toEqual({ item: 'ref:a', size: 5 });
    expect(await ask()).toEqual(first);
    expect(load).toHaveBeenCalledTimes(1);
    expect(ran).toEqual([]);
  });

  it('a key and a menu’s entry load it, then ask', async () => {
    for (const way of ['key', 'item'] as const) {
      const { manager, release, ran } = setup();
      if (way === 'key') expect(manager.handleKey(press, false)).toBe(true);
      else commandItem(manager, 'show.membrane')!.run!();
      expect(manager.active.value).toBeUndefined();
      release();
      await vi.waitFor(() => expect(manager.active.value).toBeDefined());
      expect(ran).toEqual([]);
    }
  });

  it('a run gets the defaults and is checked, as one made after it loaded', async () => {
    const { manager, release, ran } = setup();
    release();
    const calls: [object, object][] = [
      [{}, { ok: true }],
      [{ size: 99 }, { ok: false, code: 'invalid', field: 'size' }],
      [{ item: 'ref:bad' }, { ok: false, code: 'invalid', message: 'It is bad.' }],
    ];
    for (const [args, result] of calls) {
      const fresh = setup();
      fresh.release();
      expect(await fresh.manager.run('show.membrane', args)).toMatchObject(result);
      expect(await manager.run('show.membrane', args)).toMatchObject(result);
      if ((result as { ok: boolean }).ok) expect(fresh.ran).toEqual([{ item: 'ref:a', size: 3 }]);
    }
    expect(ran).toEqual([{ item: 'ref:a', size: 3 }]);
  });

  it('what its stub refuses loads nothing', async () => {
    const no = setup({ stub: { when: () => 'Not now.' } });
    expect(no.manager.open('show.membrane')).toEqual({ kind: 'blocked', reason: 'Not now.' });
    expect(await no.manager.run('show.membrane')).toMatchObject({ code: 'blocked', message: 'Not now.' });
    const says = setup({ stub: { params: () => ({ size: PD.Numeric(1) }) } });
    expect(await says.manager.run('show.membrane', { size: 'big' })).toMatchObject({ code: 'invalid' });
    for (const s of [no, says]) expect(s.load).not.toHaveBeenCalled();
  });

  it('one that says what it takes asks at once, and its run is checked again once it is whole', async () => {
    const { manager, release, ran, load } = setup({ stub: { params: () => ({ item: PD.Text('') }) } });
    const r = manager.open('show.membrane', { values: { item: 'ref:bad' } });
    if (r.kind !== 'form') throw new Error(r.kind);
    expect(load).not.toHaveBeenCalled();
    release();
    await r.invocation.confirm();
    expect(ran).toEqual([]);
    expect(r.invocation.state.value.error?.message).toBe('It is bad.');
  });

  it('a part that does not load is told to the person once, however it was asked', async () => {
    for (const way of ['open', 'run'] as const) {
      const { manager, release, told } = setup({ fail: Object.assign(new Error('Offline.'), { code: 'part.gone' }) });
      release();
      if (way === 'open')
        expect(await settled(manager.open('show.membrane'))).toEqual({ kind: 'blocked', reason: 'Offline.' });
      else
        expect(await manager.run('show.membrane', {}, { origin: 'person' })).toMatchObject({
          code: 'failed',
          detail: { code: 'part.gone' },
        });
      expect(told, way).toEqual(['failed (failed)']);
    }
  });

  it('closed or cancelled while it loads, nothing opens', async () => {
    for (const stop of ['close', 'cancel'] as const) {
      const { manager, release, told } = setup();
      const r = manager.open('show.membrane');
      expect(manager[stop]()).toBe(true);
      release();
      expect((await settled(r)).kind).toBe('blocked');
      expect(manager.active.value).toBeUndefined();
      expect(told).toEqual(['cancelled']);
    }
  });

  it('the catalogue says it is not loaded; a program loads it and asks again', async () => {
    const { manager, release, load } = setup();
    release();
    expect(manager.catalogue()[0]).toMatchObject({ unloaded: true, arguments: [] });
    expect(load).not.toHaveBeenCalled();
    expect(await manager.load('show.membrane')).toEqual({ ok: true });
    const [entry] = manager.catalogue();
    expect(entry.unloaded).toBeUndefined();
    expect(entry.arguments.map((a) => a.name)).toEqual(['item', 'size']);
    expect(await manager.load('show.membrane')).toEqual({ ok: true });
    expect(load).toHaveBeenCalledTimes(1);
    expect(await manager.load('nope')).toMatchObject({ ok: false, code: 'not-found' });
  });
});
