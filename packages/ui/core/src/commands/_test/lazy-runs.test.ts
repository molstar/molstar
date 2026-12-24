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
/** A load settled by hand. */
const deferred = () => {
  let resolve!: (m: object) => void;
  let reject!: (e: Error) => void;
  const promise = new Promise<object>((ok, no) => {
    resolve = ok;
    reject = no;
  });
  return { promise, resolve, reject };
};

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

  it('runs waiting on one failed load each fail naming their own id', async () => {
    let reject!: (e: Error) => void;
    const [a, b] = lazyRuns<Def, object>(
      [stub('x.a'), stub('x.b')],
      () => new Promise<object>((_, r) => (reject = r)),
      () => ({}),
    );
    const both = Promise.allSettled([call(a!), call(b!)]);
    reject(new Error('offline'));
    const [ra, rb] = await both;
    expect((ra as PromiseRejectedResult).reason).toMatchObject({ code: 'commands.lazy.load-failed' });
    expect(String((ra as PromiseRejectedResult).reason.message)).toContain('"x.a"');
    expect(String((rb as PromiseRejectedResult).reason.message)).toContain('"x.b"');
  });

  it('a throw from make is coded, and the next run makes again', async () => {
    const make = vi
      .fn()
      .mockImplementationOnce(() => {
        throw new Error('broken');
      })
      .mockReturnValue({ 'x.a': () => ({ data: 1 }) });
    const [a] = lazyRuns<Def, object>([stub('x.a')], async () => ({}), make);
    await expect(call(a!)).rejects.toMatchObject({ code: 'commands.lazy.make-failed' });
    expect((await call(a!)).data).toBe(1);
  });

  it("the run gets the run's options: origin, scope and its signal", async () => {
    const manager = new CommandManager<object>({ context: new State({}).asReadonly, formats });
    let got: { signal?: AbortSignal; options?: Record<string, unknown> } = {};
    manager.register(
      lazyRuns<Def, object>(
        [stub('x.a')],
        async () => ({}),
        () => ({
          'x.a': (_args, _ctx, signal, options) => {
            got = { signal, options: options as Record<string, unknown> };
            return {};
          },
        }),
      ),
    );
    const caller = new AbortController();
    await manager.run('x.a', {}, { origin: 'link', scope: { depth: 2 }, signal: caller.signal });
    expect(got.options).toMatchObject({ origin: 'link', scope: { depth: 2 }, callerSignal: caller.signal });
    expect(got.signal).toBeInstanceOf(AbortSignal);
    expect(got.options?.signal).toBe(got.signal);
    manager.retire();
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

  describe('a run ended while its chunk loads', () => {
    const setup = () => {
      const chunk = deferred();
      const load = vi.fn(() => chunk.promise);
      const effect = vi.fn(() => ({ data: 1 }));
      const manager = new CommandManager<object>({ context: new State({}).asReadonly, formats });
      const lane = { category: 'Test', effect: 'commit' as const };
      manager.register(lazyRuns<Def, object>([{ id: 'x.a', title: 'A', ...lane }], load, () => ({ 'x.a': effect })));
      manager.register([{ id: 'x.next', title: 'Next', ...lane, run: () => ({ data: 'next' }) }]);
      return { chunk, load, effect, manager };
    };

    it('ends then, though the load never settles, and the lane goes on', async () => {
      const { manager, load, effect } = setup();
      const cancel = new AbortController();
      const run = manager.run('x.a', {}, { signal: cancel.signal });
      const next = manager.run('x.next');
      await vi.waitFor(() => expect(load).toHaveBeenCalled());
      cancel.abort();
      expect(await run).toMatchObject({ ok: false, code: 'aborted' });
      expect(await next).toMatchObject({ ok: true, value: 'next' });
      expect(effect).not.toHaveBeenCalled();
      manager.retire();
    });

    it('never runs when the chunk arrives; the next run has it', async () => {
      const { manager, chunk, load, effect } = setup();
      const cancel = new AbortController();
      const run = manager.run('x.a', {}, { signal: cancel.signal });
      await vi.waitFor(() => expect(load).toHaveBeenCalled());
      // the chunk first, the cancel before the run has gone on
      chunk.resolve({});
      cancel.abort();
      expect(await run).toMatchObject({ ok: false, code: 'aborted' });
      expect(effect).not.toHaveBeenCalled();
      expect(await manager.run('x.a')).toMatchObject({ ok: true, value: 1 });
      expect(load).toHaveBeenCalledTimes(1);
      manager.retire();
    });

    it('cancelled between the chunk and the run, it does not run', async () => {
      const cancel = new AbortController();
      const effect = vi.fn(() => ({}));
      const [a] = lazyRuns<Def, object>(
        [stub('x.a')],
        async () => ({}),
        () => {
          cancel.abort();
          return { 'x.a': effect };
        },
      );
      await expect(a!.run({}, {}, cancel.signal, {})).rejects.toMatchObject({ name: 'AbortError' });
      expect(effect).not.toHaveBeenCalled();
    });

    it('leaves another run of the same load waiting; a failure after both left is nobody’s', async () => {
      const [a] = lazyRuns<Def, object>(
        [stub('x.a')],
        () => Promise.resolve({}),
        () => ({ 'x.a': () => ({ data: 1 }) }),
      );
      const cancel = new AbortController();
      const cancelled = Promise.resolve(a!.run({}, {}, cancel.signal, {}));
      const other = call(a!);
      const reason = new Error('left');
      cancel.abort(reason);
      await expect(cancelled).rejects.toBe(reason);
      expect((await other).data).toBe(1);

      const failing = deferred();
      const load = vi.fn().mockReturnValueOnce(failing.promise).mockResolvedValue({});
      const [b] = lazyRuns<Def, object>([stub('x.b')], load, () => ({ 'x.b': () => ({ data: 2 }) }));
      const left = new AbortController();
      const run = Promise.resolve(b!.run({}, {}, left.signal, {}));
      left.abort();
      await expect(run).rejects.toMatchObject({ name: 'AbortError' });
      failing.reject(new Error('offline'));
      await new Promise((r) => setTimeout(r, 0));
      expect((await call(b!)).data).toBe(2);
    });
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
