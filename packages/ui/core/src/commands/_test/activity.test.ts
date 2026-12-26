/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What runs, as a part reads it (commands §4.7): a run's args and states, an action's run, and the paint a press waits
// for, its port held.

import { State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { describe, expect, it } from 'vitest';
import { paramField } from '../../forms/param-fields.js';
import { CommandManager } from '../manager.js';
import type { CommandDefinition } from '../types.js';

type Ctx = { item: string };
type Def = CommandDefinition<Ctx>;

const tick = () => new Promise<void>((r) => setTimeout(r, 0));

/** A command whose runs end when told. */
function held(id: string, how: Partial<Def> = {}) {
  const ran: object[] = [];
  const ends: (() => void)[] = [];
  const def: Def = {
    id,
    title: id,
    category: 'T',
    ask: false,
    run: (args) => {
      ran.push(args);
      return new Promise((r) => ends.push(() => r({})));
    },
    ...how,
  };
  return { def, ran, end: () => ends.shift()!() };
}

function setup(defs: Def[], how: { painted?: boolean } = {}) {
  const context = new State<Ctx>({ item: 'a' });
  const paints: (() => void)[] = [];
  const manager = new CommandManager<Ctx>({
    readParam: paramField,
    context: context.asReadonly,
    ...(how.painted ? { painted: () => new Promise<void>((r) => paints.push(r)) } : {}),
  });
  manager.register(defs);
  const states = () => manager.runs.value.map((r) => `${r.command.id} ${r.status}`);
  return { manager, context, paints, states };
}

const NodeParams: Partial<Def> = {
  params: () => ({ node: PD.Text(''), visible: PD.Boolean(true) }),
};

describe('a run, listed', () => {
  it('has its args, whole; quiet for a preview and a gesture’s; the same object until it changes', async () => {
    const show = held('show', NodeParams);
    const look = held('look', { effect: 'view', cancellable: false });
    const { manager } = setup([show.def, look.def]);
    void manager.run('show', { node: 'n1' });
    void manager.run('look', {}, { quiet: true });
    void manager.run('look', {}, { gesture: 'g1' });
    const [a, b, c] = manager.runs.value;
    expect(a).toMatchObject({ args: { node: 'n1', visible: true }, status: 'running', cancellable: true });
    expect([a.quiet, b.quiet, c.quiet, c.gesture]).toEqual([undefined, true, true, 'g1']);
    look.end();
    await tick();
    expect(manager.runs.value).toHaveLength(2);
    expect(manager.runs.value[0]).toBe(a);
  });

  it('one that cannot stop is left once it runs; it can before', async () => {
    const save = held('save', { cancellable: false });
    const { manager, states } = setup([save.def]);
    const first = manager.run('save');
    const second = manager.run('save');
    expect(manager.runs.value.map((r) => r.cancellable)).toEqual([false, true]);
    expect(manager.cancel(manager.runs.value[1].id)).toBe(true);
    expect(await second).toMatchObject({ code: 'aborted' });
    expect(manager.cancel()).toBe(false);
    expect(states()).toEqual(['save running']);
    save.end();
    expect(await first).toMatchObject({ ok: true });
  });

  it('of a part not loaded is there at the press, the same one after; it holds no lane, and can be cancelled', async () => {
    for (const way of ['press', 'run', 'form'] as const) {
      let loaded!: () => void;
      const gate = new Promise<void>((r) => (loaded = r));
      const lazy = held('lazy', way === 'form' ? { ...NodeParams, ask: true } : {});
      lazy.def.load = async () => {
        await gate;
        delete lazy.def.load;
      };
      const other = held('other');
      const { manager, states } = setup([lazy.def, other.def]);
      const start = () => {
        if (way === 'press') return manager.press('lazy');
        if (way === 'run') return void manager.run('lazy');
        const r = manager.open('lazy', { values: { node: 'n', visible: true } });
        if (r.kind === 'form') void r.invocation.confirm();
      };
      start();
      const { id } = manager.runs.value[0];
      expect(states(), way).toEqual(['lazy loading']);
      expect(manager.cancel(id)).toBe(true);
      await tick();
      expect(states(), way).toEqual([]);
      manager.close();
      start();
      const again = manager.runs.value[0].id;
      void manager.run('other');
      expect(states(), way).toEqual(['lazy loading', 'other running']);
      loaded();
      await tick();
      expect(states(), way).toEqual(['other running', 'lazy queued']);
      expect(manager.runs.value[1].id).toBe(again);
      other.end();
      await tick();
      expect(states(), way).toEqual(['lazy running']);
      expect(lazy.ran).toHaveLength(1);
      lazy.end();
      await tick();
      expect(states(), way).toEqual([]);
    }
  });

  it('one that waits for an edit is there, and the edit’s last send is not behind it', async () => {
    const save = held('save', { awaitsEdits: true });
    const set = held('set');
    const { manager, states } = setup([save.def, set.def]);
    const edit = manager.transactions.begin({
      key: 'k',
      read: new State(0).asReadonly,
      live: false,
      send: (_, o) => manager.run('set', {}, o),
    });
    edit.update(1);
    manager.press('save');
    expect(states()).toEqual(['save queued']);
    void edit.commit();
    expect(states()).toEqual(['save queued', 'set running']);
    set.end();
    await tick();
    expect(states()).toEqual(['save running']);
    save.end();
  });
});

describe('an action’s run', () => {
  it('is matched by the values it is about, else by all; never a quiet one', async () => {
    const show = held('show', NodeParams);
    const { manager } = setup([show.def]);
    const at = (values?: object, about?: string[]) =>
      manager.activity({ command: 'show', ...(values ? { values: { ...values } } : {}), ...(about ? { about } : {}) });
    const eye = at({ node: 'n1', visible: false }, ['node']);
    const other = at({ node: 'n2' }, ['node']);
    const same = at({ node: 'n1' });
    const opposite = at({ node: 'n1', visible: false });
    const any = at(undefined, []);
    const none = at();
    const all = [eye, other, same, opposite, any, none];
    const lit = () => all.map((s) => !!s.value);
    void manager.run('show', { node: 'n1' }, { quiet: true });
    expect(lit()).toEqual([false, false, false, false, false, false]);
    void manager.run('show', { node: 'n1' });
    expect(lit()).toEqual([true, false, true, false, true, false]);
    // pressed again: refused where the same waits, else taken
    expect(manager.stillRunning('show', { node: 'n1' })).toBe(true);
    expect(manager.stillRunning('show', { node: 'n1', visible: false })).toBe(false);
    show.end();
    await tick();
    expect(eye.value?.status).toBe('running');
    show.end();
    await tick();
    expect(lit()).toEqual([false, false, false, false, false, false]);
  });

  it('stays while it runs, though what the command starts with moved; told only as its run changes', async () => {
    let report!: (n: number) => void;
    const del = held('delete', {
      params: () => ({ item: PD.Text('') }),
      defaults: (ctx) => ({ item: ctx.item }),
    });
    const { run } = del.def;
    del.def.run = (a, c, s, o) => {
      report = (current) => o!.onProgress!({ current, max: 2 });
      return run(a, c, s, o);
    };
    const look = held('look', { effect: 'view' });
    const { manager, context } = setup([del.def, look.def]);
    const seen: (string | undefined)[] = [];
    manager
      .activity({ command: 'delete' })
      .subscribe((r) => seen.push(r && `${r.status} ${r.progress?.current ?? ''}`));
    manager.press('delete');
    context.set({ item: 'b' });
    void manager.run('look');
    report(1);
    look.end();
    await tick();
    del.end();
    await tick();
    expect(seen).toEqual([undefined, 'running ', 'running 1', undefined]);
  });
});

describe('the paint before a pressed run', () => {
  it('a press, a pick, a key and a form’s run are shown, then painted, then run', async () => {
    const save = held('save', { shortcut: { key: 's' } });
    const form = held('form', { ...NodeParams, ask: true });
    const ways: [string, (m: CommandManager<Ctx>) => void, typeof save][] = [
      ['press', (m) => m.press('save'), save],
      ['pick', (m) => m.open('save'), save],
      ['key', (m) => m.handleKey({ key: 's' } as never, false), save],
      ['form', (m) => (m.open('form', { values: { node: 'n', visible: true } }) as any).invocation.confirm(), form],
    ];
    for (const [way, go, { def, ran, end }] of ways) {
      const { manager, paints, states } = setup([save.def, form.def], { painted: true });
      const action = manager.activity({ command: def.id, about: [] });
      const before = ran.length;
      go(manager);
      expect(action.value?.status, way).toBe('queued');
      await tick();
      expect([ran.length - before, paints.length], way).toEqual([0, 1]);
      // it has its place in the lane already
      const next = manager.run('save', {});
      paints[0]();
      await tick();
      expect(states(), way).toEqual([`${def.id} running`, 'save queued']);
      expect(ran.length - before, way).toBe(1);
      end();
      await tick();
      save.end();
      expect(await next, way).toMatchObject({ ok: true });
      expect(paints, way).toHaveLength(1);
    }
  });

  it('a script’s, a gesture’s, a group’s, a history run and one beside the lane never wait', async () => {
    const save = held('save');
    const undo = held('undo', { effect: 'history' });
    const turn = held('turn', { effect: 'view' });
    const { manager, paints } = setup([save.def, undo.def, turn.def], { painted: true });
    const goes = async (c: typeof save, start: () => void) => {
      const before = c.ran.length;
      start();
      await tick();
      expect(c.ran.length - before).toBe(1);
      c.end();
      await tick();
    };
    await goes(save, () => void manager.run('save'));
    await goes(save, () => void manager.run('save', {}, { origin: 'person', gesture: 'g' }));
    await goes(save, () => void manager.group('G', (g) => g.run('save'), undefined, { origin: 'person' }));
    await goes(undo, () => manager.press('undo'));
    // called in the press itself: what it does may need it (full screen)
    manager.press('turn');
    expect(turn.ran).toHaveLength(1);
    expect(paints).toEqual([]);
  });

  it('waits once: not again after its part loaded or the run ahead ended; a held key’s repeats not at all', async () => {
    const lazy = held('lazy');
    lazy.def.load = async () => void delete lazy.def.load;
    const step = held('step', { repeats: true, shortcut: { key: 'n' } });
    const { manager, paints, states } = setup([lazy.def, step.def], { painted: true });
    manager.press('lazy');
    await tick();
    expect(states()).toEqual(['lazy queued']);
    manager.handleKey({ key: 'n' } as never, false);
    expect(paints).toHaveLength(1);
    for (const p of paints) p();
    await tick();
    expect(states()).toEqual(['lazy running']);
    lazy.end();
    await tick();
    manager.press('step');
    paints[1]();
    await tick();
    expect(step.ran).toHaveLength(1);
    step.end();
    await tick();
    manager.handleKey({ key: 'n' } as never, false);
    paints[2]();
    await tick();
    step.end();
    await tick();
    manager.handleKey({ key: 'n', repeat: true } as never, false);
    await tick();
    expect([step.ran.length, paints.length]).toEqual([3, 3]);
  });

  it('cancelled meanwhile it never runs, and the lane goes on; a port that fails, or gives nothing, holds nothing', async () => {
    const save = held('save');
    const { manager, paints, states } = setup([save.def], { painted: true });
    manager.press('save');
    const next = manager.run('save', {});
    expect(manager.cancel()).toBe(true);
    await tick();
    expect(states()).toEqual(['save running']);
    paints[0]();
    save.end();
    expect(await next).toMatchObject({ ok: true });
    expect(save.ran).toHaveLength(1);
    for (const painted of [() => Promise.reject(new Error('no')), () => undefined]) {
      const m = new CommandManager<Ctx>({ context: new State<Ctx>({ item: '' }).asReadonly, painted });
      m.register([save.def]);
      m.press('save');
      await tick();
      expect(m.runs.value[0].status).toBe('running');
      save.end();
      await tick();
    }
  });
});
