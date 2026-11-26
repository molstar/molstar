/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { State } from '@molstar/core/reactive';
import { type CommandRuns, type CommandStub, lazyRuns } from '../lazy-runs.js';
import { CommandManager } from '../manager.js';
import type { CommandDefinition, CommandFormats } from '../types.js';

// Lazy runs (commands §4.2.1): the stub is the definition, the chunk gives the runs by id at the first run.

type Def = CommandDefinition<object>;
const stub = (id: string): CommandStub<Def> => ({ id, title: id, category: 'Test', effect: 'read' });
const call = (c: Def) => c.run({}, {}, new AbortController().signal, {});
const formats: CommandFormats<object> = { get: () => undefined };

describe('lazyRuns', () => {
  it('keeps the stub whole and runs its id; the chunk is loaded and made once', async () => {
    const load = vi.fn(async () => ({}));
    const make = vi.fn((): CommandRuns<Def> => ({ 'x.a': () => ({ data: 1 }), 'x.b': () => ({ data: 2 }) }));
    const when = () => true as const;
    const [a, b] = lazyRuns<Def, object>([{ ...stub('x.a'), when }, stub('x.b')], load, make);
    expect(a!.when).toBe(when);
    expect(load).not.toHaveBeenCalled();
    expect((await call(a!)).data).toBe(1);
    expect((await call(b!)).data).toBe(2);
    expect(load).toHaveBeenCalledTimes(1);
    expect(make).toHaveBeenCalledTimes(1);
  });

  it('two first runs at once share one load', async () => {
    let resolve!: (m: object) => void;
    const load = vi.fn(() => new Promise<object>((r) => (resolve = r)));
    const [a, b] = lazyRuns<Def, object>([stub('x.a'), stub('x.b')], load, () => ({
      'x.a': () => ({ data: 'a' }),
      'x.b': () => ({ data: 'b' }),
    }));
    const both = Promise.all([call(a!), call(b!)]);
    resolve({});
    expect((await both).map((r) => r.data)).toEqual(['a', 'b']);
    expect(load).toHaveBeenCalledTimes(1);
  });

  it('a failed load is coded, and the next run loads again', async () => {
    const load = vi.fn().mockRejectedValueOnce(new Error('offline')).mockResolvedValue({});
    const [a] = lazyRuns<Def, object>([stub('x.a')], load, () => ({ 'x.a': () => ({ data: 1 }) }));
    await expect(call(a!)).rejects.toMatchObject({ code: 'commands.lazy.load-failed' });
    expect((await call(a!)).data).toBe(1);
    expect(load).toHaveBeenCalledTimes(2);
  });

  it('an id the chunk lacks is a coded error, not a TypeError', async () => {
    const [a] = lazyRuns<Def, object>(
      [stub('x.a')],
      async () => ({}),
      () => ({}),
    );
    await expect(call(a!)).rejects.toMatchObject({ code: 'commands.lazy.missing-run' });
  });

  it('the owner gone during the load makes nothing', async () => {
    let resolve!: (m: object) => void;
    let alive = true;
    const make = vi.fn((): CommandRuns<Def> => ({ 'x.a': () => ({}) }));
    const [a] = lazyRuns<Def, object>([stub('x.a')], () => new Promise<object>((r) => (resolve = r)), make, {
      alive: () => alive,
    });
    const pending = call(a!);
    alive = false;
    resolve({});
    await expect(pending).rejects.toMatchObject({ code: 'commands.lazy.disposed' });
    expect(make).not.toHaveBeenCalled();
  });

  it("the host's errors replace the default ones", async () => {
    const error = vi.fn((failure: string, info: { id: string }) =>
      Object.assign(new Error(`${failure} ${info.id}`), { code: `app.${failure}` }),
    );
    const [a] = lazyRuns<Def, object>(
      [stub('x.a')],
      async () => ({}),
      () => ({}),
      { error },
    );
    await expect(call(a!)).rejects.toMatchObject({ code: 'app.missing-run', message: 'missing-run x.a' });
  });

  it("through the manager: a failure is the run's outcome with the error's code", async () => {
    const manager = new CommandManager<object>({ context: new State({}).asReadonly, formats });
    manager.register(
      lazyRuns<Def, object>(
        [stub('x.a')],
        async () => ({}),
        () => ({}),
      ),
    );
    const out = await manager.run('x.a');
    expect(out).toMatchObject({ ok: false, code: 'failed', detail: { code: 'commands.lazy.missing-run' } });
    manager.retire();
  });
});
