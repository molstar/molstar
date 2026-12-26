/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Several runs as one step: `group` (commands §4.6) and the lane it takes (§4.7).

import { describe, expect, it } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { State } from '@molstar/core/reactive';
import type { GroupScope } from '../group.js';
import { CommandManager } from '../manager.js';
import type {
  CommandDefinition,
  CommandEffect,
  CommandGroupHooks,
  CommandOutcome,
  CommandResult,
  CommandRunOptions,
} from '../types.js';
import { paramField } from '../../forms/param-fields.js';

interface Ctx {
  log: string[];
}

const tick = () => new Promise((r) => setTimeout(r, 0));

function make(commands: CommandDefinition<Ctx>[] = [], groupHooks?: CommandGroupHooks) {
  const context = new State<Ctx>({ log: [] });
  const manager = new CommandManager<Ctx>({
    readParam: paramField,
    context: context.asReadonly,
    formats: { get: () => undefined },
    ...(groupHooks ? { groupHooks } : {}),
  });
  const outcomes: CommandOutcome<Ctx>[] = [];
  manager.outcomes.subscribe((o) => outcomes.push(o));
  const log = context.value.log;
  const write = (line: string) => log.push(line);
  const step = (id: string, effect: CommandEffect = 'commit', result: CommandResult = {}): CommandDefinition<Ctx> => ({
    id,
    title: id,
    category: 'T',
    effect,
    run: () => {
      write(id);
      return result;
    },
  });
  manager.register([
    step('t.a', 'commit', { changed: true }),
    step('t.b', 'commit', { changed: false }),
    step('t.view', 'view'),
    step('t.undo', 'history'),
    {
      id: 't.fail',
      title: 'Fail',
      category: 'T',
      run: () => {
        write('t.fail');
        throw new Error('It broke.');
      },
    },
    ...commands,
  ]);
  return { manager, outcomes, log, write };
}

/** Hooks that write what they are asked. */
function hooks(write: (line: string) => void): CommandGroupHooks {
  return {
    begin: (label) => write(`begin ${label}`),
    commit: () => write('commit'),
    rollback: () => write('rollback'),
  };
}

/** A command that waits for `finish()`, honoring its signal. */
function gated(id: string, write: (line: string) => void, effect: CommandEffect = 'commit') {
  let finish = () => {};
  const command: CommandDefinition<Ctx> = {
    id,
    title: id,
    category: 'T',
    effect,
    run: (_a, _c, signal) =>
      new Promise<CommandResult>((resolve, reject) => {
        write(`start ${id}`);
        finish = () => resolve({});
        signal.addEventListener('abort', () => reject(new Error('aborted')));
      }),
  };
  return { command, finish: () => finish() };
}

describe('group(label, fn, hooks?, options?)', () => {
  it('takes the lane as one commit run titled label', async () => {
    const { manager, write, log } = make();
    let release = () => {};
    const g = manager.group(
      'Preset',
      async ({ run }) => {
        await new Promise<void>((r) => {
          release = r;
        });
        await run('t.a');
      },
      hooks(write),
    );
    await tick();
    expect(manager.runs.value).toMatchObject([{ command: { title: 'Preset' }, effect: 'commit', status: 'running' }]);
    expect(manager.running.value?.command.title).toBe('Preset');
    // A host's lane run queues behind it; the menu refuses a lane command with the group's title.
    const queued = manager.run('t.b');
    await tick();
    expect(manager.runs.value.map((r) => r.status)).toEqual(['running', 'queued']);
    expect(manager.open('t.b')).toEqual({ kind: 'blocked', reason: 'Preset is still running.' });
    release();
    expect(await g).toMatchObject({ ok: true });
    await queued;
    expect(log).toEqual(['begin Preset', 't.a', 'commit', 't.b']);
  });

  it("its bound run passes the group's lane inline, never queued behind it", async () => {
    const { manager, log, write } = make();
    const r = await manager.group(
      'Two',
      async ({ run }) => {
        const a = await run('t.a');
        const b = await run('t.b');
        return [a.ok, b.ok];
      },
      hooks(write),
    );
    expect(r).toMatchObject({ ok: true, value: [true, true] });
    expect(log).toEqual(['begin Two', 't.a', 't.b', 'commit']);
    expect(manager.runs.value).toEqual([]);
  });

  it("its runs take the group's signal and origin unless they give their own", async () => {
    const seen: (CommandRunOptions | undefined)[] = [];
    const inner = (id: string): CommandDefinition<Ctx> => ({
      id,
      title: id,
      category: 'T',
      run: (_a, _c, _s, options) => {
        seen.push(options);
        return {};
      },
    });
    const slow = gated('t.slow', () => {});
    const { manager } = make([inner('t.o1'), inner('t.o2'), slow.command]);
    await manager.group(
      'Origins',
      async ({ run }) => {
        await run('t.o1');
        await run('t.o2', {}, { origin: 'script' });
      },
      undefined,
      { origin: 'link' },
    );
    expect(seen.map((o) => o?.origin)).toEqual(['link', 'script']);
    // The group's scope travels as its origin does: to its runs, a joined group's and to `begin`, unless a run gives its own.
    seen.length = 0;
    const scope = { depth: 2 };
    const begun: unknown[] = [];
    const told = { ...hooks(() => {}), begin: (_: string, o?: object) => void begun.push(o) };
    await manager.group(
      'Scoped',
      async ({ run, group }) => {
        await run('t.o1');
        await run('t.o2', {}, { scope: { depth: 9 } });
        await group('Inner', async (inner) => void (await inner.run('t.o1')));
      },
      told,
      { scope },
    );
    expect(seen.map((o) => o?.scope)).toEqual([scope, { depth: 9 }, scope]);
    expect(begun).toEqual([{ scope }]);
    seen.length = 0;
    // one given an origin alone is not under the group's scope, in it and in a joined one
    await manager.group(
      'Asked',
      async ({ run, group }) => {
        await run('t.o1', {}, { origin: 'link' });
        await group('Inner', async (inner) => void (await inner.run('t.o1')), { origin: 'link' });
      },
      undefined,
      { origin: 'person', scope },
    );
    expect(seen.map((o) => [o?.origin, o?.scope])).toEqual([
      ['link', undefined],
      ['link', undefined],
    ]);
    seen.length = 0;
    // one that joins a command's run has its own
    const composing: CommandDefinition<Ctx> = {
      id: 't.composes',
      title: 'Composes',
      category: 'T',
      effect: 'commit',
      run: async (_a, _c, signal) => {
        await manager.group('Joined', async (g) => void (await g.run('t.o1')), undefined, { signal, scope });
        return {};
      },
    };
    manager.register([composing]);
    await manager.run('t.composes');
    expect(seen.map((o) => o?.scope)).toEqual([scope]);
    seen.length = 0;
    // The group's signal: cancelling the group aborts the run inside it.
    let inside: Promise<unknown> | undefined;
    const g = manager.group('Cancelled', async ({ run }) => {
      inside = run('t.slow');
      await inside;
    });
    await tick();
    expect(manager.cancel(manager.runs.value[0].id)).toBe(true);
    expect(await g).toMatchObject({ ok: false, code: 'aborted' });
    expect(await inside).toMatchObject({ ok: false, code: 'aborted' });
  });

  it('hooks.begin before fn, commit when fn resolves and every inner run succeeded', async () => {
    const { manager, log, write } = make();
    await manager.group(
      'Ok',
      async ({ run }) => {
        write('fn');
        await run('t.a');
      },
      hooks(write),
    );
    expect(log).toEqual(['begin Ok', 'fn', 't.a', 'commit']);
  });

  it("hooks.begin is told the group's origin (the host's checkpoint knows who asked)", async () => {
    const { manager } = make();
    const seen: unknown[] = [];
    const told = { ...hooks(() => {}), begin: (_: string, o?: { origin?: string }) => void seen.push(o) };
    await manager.group('Linked', async ({ run }) => void (await run('t.a')), told, { origin: 'link' });
    await manager.group('Plain', async ({ run }) => void (await run('t.a')), told);
    expect(seen).toEqual([{ origin: 'link' }, {}]);
  });

  it("the first failing inner run aborts the group's signal, is the group's result, and rolls back", async () => {
    const { manager, log, write } = make();
    let signal: AbortSignal | undefined;
    let after: unknown;
    const r = await manager.group(
      'Broken',
      async (scope) => {
        signal = scope.signal;
        await scope.run('t.a');
        await scope.run('t.fail');
        // The caller went on: the group already failed, and its later runs are aborted.
        after = await scope.run('t.b');
        return 'never';
      },
      hooks(write),
    );
    expect(r).toEqual({ ok: false, code: 'failed', message: 'It broke.' });
    expect(signal?.aborted).toBe(true);
    expect(after).toMatchObject({ ok: false, code: 'aborted' });
    expect(log).toEqual(['begin Broken', 't.a', 't.fail', 'rollback']);
  });

  it('rollback when fn throws, or when an inner run is refused', async () => {
    const { manager, log, write } = make();
    expect(
      await manager.group(
        'Throws',
        async () => {
          throw Object.assign(new Error('No.'), { code: 'app.no' });
        },
        hooks(write),
      ),
    ).toEqual({ ok: false, code: 'failed', message: 'No.', detail: { code: 'app.no' } });
    expect(
      await manager.group(
        'Unknown',
        async ({ run }) => {
          await run('t.nope');
        },
        hooks(write),
      ),
    ).toMatchObject({ ok: false, code: 'not-found' });
    expect(log).toEqual(['begin Throws', 'rollback', 'begin Unknown', 'rollback']);
  });

  it('one outcome on outcomes, none for inner runs', async () => {
    const { manager, outcomes } = make();
    const person = { origin: 'person' };
    const one = async ({ run }: GroupScope) => {
      await run('t.a');
      await run('t.view');
    };
    await manager.group('One', one, undefined, person);
    await manager.group('Two', async ({ run }) => void (await run('t.fail')), undefined, person);
    expect(outcomes.map((o) => [o.kind, o.command.title])).toEqual([
      ['done', 'One'],
      ['failed', 'Two'],
    ]);
  });

  it("its changed is true when any inner run's was", async () => {
    const { manager } = make();
    const both = await manager.group('Both', async ({ run }) => {
      await run('t.b');
      await run('t.a');
    });
    expect(both).toMatchObject({ ok: true, result: { changed: true } });
    const none = await manager.group('None', async ({ run }) => {
      await run('t.b');
    });
    expect(none).toMatchObject({ ok: true, result: { changed: false } });
    // An inner run that does not say leaves it unsaid.
    const unsaid = await manager.group('Unsaid', async ({ run }) => {
      await run('t.b');
      await run('t.view');
    });
    expect(unsaid.ok && unsaid.result.changed).toBeUndefined();
  });

  it('a group inside a group joins the outer one: one step, and its failure fails the outer', async () => {
    const { manager, log, write, outcomes } = make();
    const r = await manager.group(
      'Outer',
      async ({ signal, run }) => {
        await run('t.a');
        const inner = await manager.group('Inner', async (s) => s.run('t.b'), hooks(write), { signal });
        expect(inner).toMatchObject({ ok: true, result: { changed: false } });
        return manager.group('Breaks', async (s) => s.run('t.fail'), hooks(write), { signal });
      },
      hooks(write),
      { origin: 'person' },
    );
    expect(r).toMatchObject({ ok: false, message: 'It broke.' });
    expect(log).toEqual(['begin Outer', 't.a', 't.b', 't.fail', 'rollback']);
    expect(outcomes.map((o) => o.command.title)).toEqual(['Outer']);
  });

  it("default hooks from the manager's constructor; a call's own hooks win", async () => {
    const written: string[] = [];
    const { manager, log, write } = make(
      [],
      hooks((l) => written.push(l)),
    );
    await manager.group('Default', async ({ run }) => run('t.a'));
    await manager.group('Own', async ({ run }) => run('t.a'), hooks(write));
    expect(written).toEqual(['begin Default', 'commit']);
    expect(log).toEqual(['t.a', 'begin Own', 't.a', 'commit']);
  });

  it('a group behind a lane run waits its turn; aborted while it waits, no hook runs', async () => {
    const { manager, log, write } = make();
    const slow = gated('t.slow', write);
    manager.register([slow.command]);
    const s = manager.run('t.slow');
    const waiting = manager.group('Waits', async ({ run }) => run('t.a'), hooks(write));
    const caller = new AbortController();
    const dropped = manager.group('Dropped', async ({ run }) => run('t.a'), hooks(write), { signal: caller.signal });
    await tick();
    expect(manager.runs.value.map((r) => [r.command.title, r.status])).toEqual([
      ['t.slow', 'running'],
      ['Waits', 'queued'],
      ['Dropped', 'queued'],
    ]);
    caller.abort();
    expect(await dropped).toMatchObject({ ok: false, code: 'aborted' });
    slow.finish();
    await s;
    expect(await waiting).toMatchObject({ ok: true });
    expect(log).toEqual(['start t.slow', 'begin Waits', 't.a', 'commit']);
  });

  it('a history run inside a group is refused', async () => {
    const { manager, log } = make();
    const r = await manager.group('Undoing', async ({ run }) => run('t.undo'));
    expect(r).toMatchObject({ ok: false, code: 'blocked', message: 'Undoing is still running.' });
    expect(log).toEqual([]);
  });

  it("its bound run's signature is run's", async () => {
    const { manager } = make();
    await manager.group('Typed', async ({ run }) => {
      // @ts-expect-error a command id is a string
      await run(42);
      // @ts-expect-error the options are run's
      await run('t.a', {}, { origin: 3 });
    });
    expect(true).toBe(true);
  });
});

describe('joining a running lane run', () => {
  it("a group with a lane run's signal joins it", async () => {
    const { manager, log, write, outcomes } = make();
    let joined: unknown;
    const preset: CommandDefinition<Ctx> = {
      id: 't.preset',
      title: 'Preset',
      category: 'T',
      run: async (_a, _c, signal) => {
        // A lane command composing others: no lane taken, no hooks (the run is the step), no outcome of its own.
        joined = await manager.group(
          'Parts',
          async ({ run }) => {
            await run('t.a');
            await run('t.b');
            return 2;
          },
          hooks(write),
          { signal },
        );
        return { message: 'preset' };
      },
    };
    manager.register([preset]);
    expect(await manager.run('t.preset', {}, { origin: 'person' })).toMatchObject({ ok: true, message: 'preset' });
    expect(joined).toMatchObject({ ok: true, value: 2, result: { changed: true, data: 2 } });
    expect(log).toEqual(['t.a', 't.b']);
    expect(outcomes.map((o) => [o.kind, o.command.id])).toEqual([['done', 't.preset']]);
  });

  it('a group joined twice is one step', async () => {
    const { manager, log, write, outcomes } = make();
    const preset: CommandDefinition<Ctx> = {
      id: 't.preset',
      title: 'Preset',
      category: 'T',
      run: async (_a, _c, signal) => {
        await manager.group('First', async ({ run }) => run('t.a'), undefined, { signal });
        await manager.group('Second', async ({ run }) => run('t.b'), undefined, { signal });
        return {};
      },
    };
    manager.register([preset]);
    // A group runs the preset; the preset's two groups join it: one begin, one commit, one outcome.
    const r = await manager.group('Apply', async ({ run }) => run('t.preset'), hooks(write), { origin: 'person' });
    expect(r).toMatchObject({ ok: true });
    expect(log).toEqual(['begin Apply', 't.a', 't.b', 'commit']);
    expect(outcomes.map((o) => o.command.title)).toEqual(['Apply']);
  });
});

describe('the nested-run rule', () => {
  it("a lane run inside a group's inner run is blocked, never a deadlock", async () => {
    let nested: unknown;
    let beside: unknown;
    const inner: CommandDefinition<Ctx> = {
      id: 't.inner',
      title: 'Inner',
      category: 'T',
      run: async (_a, _c, signal) => {
        nested = await manager.run('t.b', {}, { signal });
        beside = await manager.run('t.view', {}, { signal });
        return {};
      },
    };
    const { manager, log } = make([inner]);
    const r = await manager.group('Group', async ({ run }) => run('t.inner'));
    expect(r).toMatchObject({ ok: true });
    expect(nested).toMatchObject({ ok: false, code: 'blocked' });
    expect((nested as { message: string }).message).toContain('t.b cannot run inside Inner');
    expect(beside).toMatchObject({ ok: true });
    expect(log).toEqual(['t.view']);
  });

  it('a menu run, a host run and a group share one queue', async () => {
    const { manager, log, write, outcomes } = make([
      {
        id: 't.form',
        title: 'Form…',
        category: 'T',
        params: () => ({ name: PD.Text('x') }),
        run: (args) => {
          write(`form ${args.name}`);
          return {};
        },
      },
    ]);
    const slow = gated('t.slow', write);
    manager.register([slow.command]);
    // The menu's form opens before the lane is busy; a host's run takes the lane; the group and the form queue.
    const opened = manager.open('t.form', { values: { name: 'y' } });
    if (opened.kind !== 'form') throw new Error('expected a form');
    const person = { origin: 'person' };
    const host = manager.run('t.slow', {}, person);
    const group = manager.group('G', async ({ run }) => run('t.a'), hooks(write), person);
    const form = opened.invocation.confirm();
    await tick();
    expect(manager.runs.value.map((r) => [r.command.title, r.status])).toEqual([
      ['t.slow', 'running'],
      ['G', 'queued'],
      ['Form…', 'queued'],
    ]);
    slow.finish();
    await host;
    await group;
    await form;
    expect(log).toEqual(['start t.slow', 'begin G', 't.a', 'commit', 'form y']);
    expect(outcomes.map((o) => [o.kind, o.command.title])).toEqual([
      ['done', 't.slow'],
      ['done', 'G'],
      ['done', 'Form…'],
    ]);
  });
});

describe('a group ends after its runs', () => {
  it('a group settles its inner runs before commit', async () => {
    const { manager, log, write } = make();
    const slow = gated('t.slow', write);
    manager.register([slow.command]);
    // `fn` fires a run and does not await it: the group waits for it, and the next lane run waits for the group.
    const g = manager.group(
      'Fired',
      async ({ run }) => {
        void run('t.slow');
      },
      hooks(write),
    );
    const next = manager.run('t.a');
    await tick();
    expect(log).toEqual(['begin Fired', 'start t.slow']);
    expect(manager.running.value?.command.title).toBe('Fired');
    slow.finish();
    expect(await g).toMatchObject({ ok: true });
    await next;
    expect(log).toEqual(['begin Fired', 'start t.slow', 'commit', 't.a']);
  });

  it('a fired inner run that fails rolls the group back', async () => {
    const { manager, log, write } = make();
    const r = await manager.group(
      'Fired',
      async ({ run }) => {
        void run('t.fail');
      },
      hooks(write),
    );
    expect(r).toMatchObject({ ok: false, message: 'It broke.' });
    expect(log).toEqual(['begin Fired', 't.fail', 'rollback']);
  });

  it("an inner run given its own signal is aborted by the group's first failure too", async () => {
    const { manager, write } = make();
    const slow = gated('t.slow', write);
    manager.register([slow.command]);
    let own: Promise<unknown> | undefined;
    const r = await manager.group('Chained', async ({ run }) => {
      own = run('t.slow', {}, { signal: new AbortController().signal });
      await run('t.fail');
    });
    expect(r).toMatchObject({ ok: false, message: 'It broke.' });
    expect(await own).toMatchObject({ ok: false, code: 'aborted' });
  });

  it('aborted while begin runs: fn never runs, and it rolls back', async () => {
    const { manager, log, write } = make();
    const caller = new AbortController();
    const r = await manager.group(
      'Begun',
      async () => {
        write('fn');
      },
      {
        begin: () => {
          write('begin');
          caller.abort();
        },
        commit: () => {
          write('commit');
        },
        rollback: () => {
          write('rollback');
        },
      },
      { signal: caller.signal },
    );
    expect(r).toMatchObject({ ok: false, code: 'aborted' });
    expect(log).toEqual(['begin', 'rollback']);
  });
});

describe('nesting by scope and by signal', () => {
  it('scope.group joins the group without passing its signal', async () => {
    const { manager, log, write, outcomes } = make();
    const r = await manager.group(
      'Outer',
      async ({ group }) => {
        const inner = await group('Inner', async ({ run }) => run('t.a'));
        expect(inner).toMatchObject({ ok: true, result: { changed: true } });
        return group('Breaks', async ({ run }) => run('t.fail'));
      },
      hooks(write),
      { origin: 'person' },
    );
    expect(r).toMatchObject({ ok: false, message: 'It broke.' });
    expect(log).toEqual(['begin Outer', 't.a', 't.fail', 'rollback']);
    expect(outcomes.map((o) => o.command.title)).toEqual(['Outer']);
  });

  it("a group given a view run's signal inside a group joins that group", async () => {
    let joined: unknown;
    const view: CommandDefinition<Ctx> = {
      id: 't.look',
      title: 'Look',
      category: 'T',
      effect: 'view',
      run: async (_a, _c, signal) => {
        joined = await manager.group('From a view', async ({ run }) => run('t.a'), undefined, { signal });
        return {};
      },
    };
    const { manager, log, write } = make([view]);
    const r = await manager.group('Outer', async ({ run }) => run('t.look'), hooks(write));
    expect(r).toMatchObject({ ok: true, result: { changed: true } });
    expect(joined).toMatchObject({ ok: true });
    expect(log).toEqual(['begin Outer', 't.a', 'commit']);
  });

  it("a lane run given a view run's signal inside a group is blocked", async () => {
    let nested: unknown;
    const view: CommandDefinition<Ctx> = {
      id: 't.look',
      title: 'Look',
      category: 'T',
      effect: 'view',
      run: async (_a, _c, signal) => {
        nested = await manager.run('t.a', {}, { signal });
        return {};
      },
    };
    const { manager, log } = make([view]);
    await manager.group('Outer', async ({ run }) => run('t.look'));
    expect(nested).toMatchObject({ ok: false, code: 'blocked' });
    expect((nested as { message: string }).message).toContain('t.a cannot run inside Look');
    expect(log).toEqual([]);
  });

  it("a group or a lane run given a non-lane run's signal outside a group is a host call: it queues", async () => {
    const { manager, log, write } = make();
    const slow = gated('t.slow', write);
    let group: Promise<unknown> | undefined;
    let lane: Promise<unknown> | undefined;
    const view: CommandDefinition<Ctx> = {
      id: 't.look',
      title: 'Look',
      category: 'T',
      effect: 'view',
      run: (_a, _c, signal) => {
        group = manager.group('From a view', async ({ run }) => run('t.a'), hooks(write), { signal });
        lane = manager.run('t.b', {}, { signal });
        return {};
      },
    };
    manager.register([slow.command, view]);
    const s = manager.run('t.slow');
    expect(await manager.run('t.look')).toMatchObject({ ok: true });
    await tick();
    expect(manager.runs.value.map((r) => [r.command.title, r.status])).toEqual([
      ['t.slow', 'running'],
      ['From a view', 'queued'],
      ['t.b', 'queued'],
    ]);
    slow.finish();
    await s;
    expect(await group).toMatchObject({ ok: true });
    expect(await lane).toMatchObject({ ok: true });
    expect(log).toEqual(['start t.slow', 'begin From a view', 't.a', 'commit', 't.b']);
  });
});
