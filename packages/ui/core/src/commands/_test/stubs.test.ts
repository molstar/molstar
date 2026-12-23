/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A stub's every way in (commands §4.2.1): it loads its part first, then goes on as the whole command does.

import { State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { describe, expect, it, vi } from 'vitest';
import { CommandManager, type OpenResult } from '../manager.js';
import type { CommandArgs, CommandDefinition } from '../types.js';
import { paramField } from '../../forms/param-fields.js';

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
    readParam: paramField,
    context: new State<Ctx>({ item: 'ref:a' }).asReadonly,
    formats: { get: () => undefined },
  });
  const remove = manager.register([command]);
  const told: string[] = [];
  manager.outcomes.subscribe((o) => told.push(`${o.kind}${o.kind === 'failed' && o.code ? ` (${o.code})` : ''}`));
  return { manager, ran, load, release, told, remove };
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

  it('a key loads it, then asks; a part’s press loads it, then runs, as nothing it needs is left (§7)', async () => {
    for (const way of ['key', 'item'] as const) {
      const { manager, release, ran } = setup();
      if (way === 'key') expect(manager.handleKey(press, false)).toBe(true);
      else manager.resolve({ command: 'show.membrane' })!.run!();
      expect(manager.active.value).toBeUndefined();
      release();
      if (way === 'key') {
        await vi.waitFor(() => expect(manager.active.value).toBeDefined());
        expect(ran).toEqual([]);
      } else {
        await vi.waitFor(() => expect(ran).toEqual([{ item: 'ref:a', size: 3 }]));
        expect(manager.active.value).toBeUndefined();
      }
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

  // every way out of a pick that loads: what stops it, and what may open after it
  const outs: [string, (m: CommandManager<Ctx>, remove: () => void) => unknown][] = [
    ['close', (m) => m.close()],
    ['cancel', (m) => expect(m.cancel()).toBe(true)],
    ['another command that runs', (m) => m.open('other')],
    ['another command that asks', (m) => m.open('asks')],
    ['another command’s key', (m) => m.handleKey({ ...(press as object), key: 'o', code: 'KeyO' } as never, false)],
    ['its removal', (_m, remove) => remove()],
    ['the manager’s end', (m) => m.retire()],
  ];
  const kinds: [string, Partial<Def>][] = [
    ['does not say what it takes', {}],
    ['says it and does not ask', { params: () => ({ size: PD.Numeric(1) }), ask: false }],
  ];
  it.each(outs.flatMap(([out, leave]) => kinds.map(([kind, stub]) => [kind, out, stub, leave] as const)))(
    'one that %s, left by %s while it loads: nothing opens or runs later',
    async (_kind, out, stub, leave) => {
      const { manager, release, told, ran, remove } = setup({ stub, whole: { ask: stub.ask } });
      manager.register([
        { id: 'other', title: 'Other', category: 'All', shortcut: { key: 'o', mod: true }, run: () => ({}) },
        { id: 'asks', title: 'Asks', category: 'All', params: () => ({ n: PD.Numeric(1) }), run: () => ({}) },
      ]);
      const r = manager.open('show.membrane');
      expect(r.kind).toBe('loading');
      leave(manager, remove);
      // at once, not when the part lands
      expect(await settled(r)).toEqual({ kind: 'dropped' });
      release();
      await new Promise((done) => setTimeout(done, 0));
      expect(ran).toEqual([]);
      expect(manager.active.value?.command.id).toBe(out === 'another command that asks' ? 'asks' : undefined);
      // gone with its registration, there is no one to tell
      if (out !== 'its removal' && out !== 'the manager’s end')
        expect(told.filter((t) => t === 'cancelled')).toHaveLength(1);
    },
  );

  it('a pick refused leaves it: it goes on', async () => {
    const { manager, release } = setup();
    manager.register([{ id: 'no', title: 'No', category: 'All', when: () => 'Not now.', run: () => ({}) }]);
    const r = manager.open('show.membrane');
    expect(manager.open('no').kind).toBe('blocked');
    release();
    expect((await settled(r)).kind).toBe('form');
  });

  it('pressed again while it loads, it runs once, and the second press is told (§7)', async () => {
    const { manager, release, load, ran } = setup();
    const said: string[] = [];
    manager.outcomes.subscribe((o) => said.push(o.kind));
    const item = manager.resolve({ command: 'show.membrane' })!;
    item.run!();
    item.run!();
    release();
    await vi.waitFor(() => expect(said).toEqual(['blocked', 'done']));
    expect([ran.length, load.mock.calls.length]).toEqual([1, 1]);
  });

  it('a held key’s repeats wait for the end of the run, also of one that loaded first', async () => {
    let end!: () => void;
    let runs = 0;
    const run = () => {
      runs++;
      return new Promise<object>((r) => (end = () => r({})));
    };
    const { manager, release } = setup({
      stub: { repeats: true },
      whole: { params: undefined, defaults: undefined, check: undefined, repeats: true, run },
    });
    const repeat = () => manager.handleKey({ ...(press as object), repeat: true } as never, false);
    manager.handleKey(press, false);
    repeat();
    release();
    await vi.waitFor(() => expect(runs).toBe(1));
    for (let i = 0; i < 3; i++) {
      repeat();
      await new Promise((r) => setTimeout(r, 0));
    }
    expect(runs).toBe(1);
    end();
    await new Promise((r) => setTimeout(r, 0));
    repeat();
    expect(runs).toBe(2);
    end();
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
