/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a host does before a run waits for the lane (commands §4.7, `ahead`), whatever way it was started.

import { describe, expect, it, vi } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { State } from '@molstar/core/reactive';
import { paramField } from '../../forms/param-fields.js';
import { type AheadOf, CommandManager, type RunAhead } from '../manager.js';
import type { CommandDefinition, CommandOutcome, CommandRunOptions } from '../types.js';

const tick = () => new Promise((r) => setTimeout(r, 0));

/** `load` (asks for a url, or not) reads ahead until let go; `edit` does not. */
function make() {
  const log: string[] = [];
  const reads: { url: string; signal: AbortSignal; done(more?: object): void; fail(e: unknown): void }[] = [];
  const ended: boolean[] = [];
  let again: ((signal: AbortSignal) => Promise<object | undefined>) | undefined;
  const run =
    (id: string): CommandDefinition<object>['run'] =>
    async (args, _c, _s, options) => {
      log.push(`${id} ${JSON.stringify(args)} ${(options as { held?: string }).held ?? ''}`.trim());
      return {};
    };
  const context = new State<object>({});
  const manager = new CommandManager<object>({
    readParam: paramField,
    context: context.asReadonly,
    ahead: ({ command, prepare }: RunAhead<object>): AheadOf | undefined => {
      const args = command.id.startsWith('load') ? prepare() : undefined;
      if (!args) return undefined;
      return {
        start: (signal) =>
          new Promise((resolve, reject) => {
            reads.push({ url: String(args.url), signal, done: (m = { held: 'read' }) => resolve(m), fail: reject });
          }),
        ...(again ? { again } : {}),
        ended: (r) => void ended.push(r.ok),
      };
    },
  });
  const params = () => ({ url: PD.Text('a', { isRequired: true }) });
  const base = { title: 'Load', category: 'Test', params };
  manager.register([
    { ...base, id: 'load', ask: false, run: run('load') },
    { ...base, id: 'load-form', run: run('load-form') },
    { id: 'edit', title: 'Edit', category: 'Test', run: run('edit') },
    { id: 'undo', title: 'Undo', category: 'Test', effect: 'history', run: run('undo') },
  ]);
  const outcomes: CommandOutcome<object>[] = [];
  manager.outcomes.subscribe((o) => outcomes.push(o));
  return { manager, log, reads, ended, outcomes, again: (f: typeof again) => (again = f) };
}

describe('before the lane, whoever started it (commands §4.7)', () => {
  const ways: [string, (m: CommandManager<object>) => unknown][] = [
    ["a host's run", (m) => m.run('load', { url: 'u' })],
    ['a pick', (m) => m.open('load', { values: { url: 'u' } })],
    [
      "a form's run",
      (m) => {
        const r = m.open('load-form', { values: { url: 'u' } });
        return r.kind === 'form' && r.invocation.confirm();
      },
    ],
  ];
  it.each(ways)('%s: listed at once, holds nobody up, runs with what was read', async (_name, start) => {
    const { manager, log, reads, ended } = make();
    void start(manager);
    await tick();
    expect(reads.map((r) => r.url)).toEqual(['u']);
    expect(manager.runs.value.map((r) => r.status)).toEqual(['loading']);
    expect(manager.running.value).toBeUndefined();
    expect((await manager.run('edit')).ok).toBe(true);
    expect((await manager.run('undo')).ok).toBe(true);
    expect(log).toEqual(['edit {}', 'undo {}']);
    reads[0].done();
    await tick();
    expect(log.at(-1)).toMatch(/^load(-form)? {"url":"u"} read$/);
    expect(ended).toEqual([true]);
    expect(manager.runs.value).toEqual([]);
  });

  it('a form closes as it starts, and another command opens meanwhile; its outcome is told', async () => {
    const { manager, reads, outcomes } = make();
    const r = manager.open('load-form', { values: { url: 'u' } });
    if (r.kind !== 'form') throw new Error(r.kind);
    void r.invocation.confirm();
    await tick();
    expect(manager.active.value).toBeUndefined();
    expect(manager.open('load-form').kind).toBe('form');
    reads[0].done();
    await tick();
    expect(outcomes.map((o) => o.kind)).toEqual(['done']);
  });

  it('Cancel stops what is read and the run', async () => {
    const { manager, log, reads, ended, outcomes } = make();
    const r = manager.run('load', { url: 'u' }, { origin: 'person' });
    await tick();
    expect(manager.cancel(manager.runs.value[0].id)).toBe(true);
    expect(await r).toMatchObject({ ok: false, code: 'aborted' });
    expect(reads[0].signal.aborted).toBe(true);
    expect([log, ended, outcomes.map((o) => o.kind)]).toEqual([[], [false], ['cancelled']]);
  });

  it('a throw refuses the run with its code', async () => {
    const { manager, reads, ended, outcomes } = make();
    const r = manager.run('load', { url: 'u' }, { origin: 'person' });
    await tick();
    reads[0].fail(Object.assign(new Error('Not now'), { code: 'x.y' }));
    expect(await r).toMatchObject({ ok: false, code: 'blocked', message: 'Not now', detail: { code: 'x.y' } });
    expect([ended, outcomes.map((o) => o.kind)]).toEqual([[false], ['blocked']]);
  });

  it('is not asked of a run of a group, nor a dry run', async () => {
    const { manager, reads, log } = make();
    await manager.group('g', (g) => g.run('load', { url: 'u' }));
    await manager.run('load', { url: 'u' }, { dryRun: true } as CommandRunOptions);
    expect([reads, log]).toEqual([[], ['load {"url":"u"}']]);
  });

  it('runs once more when it says so', async () => {
    const { manager, reads, log, ended, again } = make();
    let n = 0;
    again(async () => (n++ ? undefined : { held: 'second' }));
    const r = manager.run('load', { url: 'u' });
    await tick();
    reads[0].done();
    expect((await r).ok).toBe(true);
    expect(log).toEqual(['load {"url":"u"} read', 'load {"url":"u"} second']);
    expect(ended).toEqual([true]);
  });

  it('stopped, and what it asks never answers: given up, what comes later is nobody’s', async () => {
    const { manager, reads, ended, log, again } = make();
    let late!: (more: object) => void;
    again(() => new Promise((done) => (late = done)));
    const r = manager.run('load', { url: 'u' });
    await tick();
    reads[0].done();
    await tick();
    vi.useFakeTimers();
    try {
      manager.cancel(manager.runs.value[0].id);
      await vi.advanceTimersByTimeAsync(4900);
      expect([ended, manager.runs.value.length]).toEqual([[], 1]);
      await vi.advanceTimersByTimeAsync(200);
      expect(await r).toMatchObject({ ok: false, code: 'aborted' });
    } finally {
      vi.useRealTimers();
    }
    late({ held: 'late' });
    await tick();
    expect([ended, manager.runs.value, log]).toEqual([[false], [], ['load {"url":"u"} read']]);
  });

  it('stopped while it is asked whether to run again: answered as stopped, once that is over', async () => {
    const { manager, reads, ended, again } = make();
    let isBack = false;
    again(
      (signal) =>
        new Promise((done) =>
          signal.addEventListener('abort', () =>
            setTimeout(() => {
              isBack = true;
              done(undefined);
            }),
          ),
        ),
    );
    const r = manager.run('load', { url: 'u' });
    await tick();
    reads[0].done();
    await tick();
    manager.cancel(manager.runs.value[0].id);
    expect(await r).toMatchObject({ ok: false, code: 'aborted' });
    expect([isBack, ended]).toEqual([true, [false]]);
  });

  it('a host that never has enough is stopped', async () => {
    const { manager, reads, log, ended, again } = make();
    again(async () => ({ held: 'more' }));
    const r = manager.run('load', { url: 'u' });
    await tick();
    reads[0].done();
    expect(await r).toMatchObject({ ok: false, message: 'Load was run 100 times and is not done.' });
    expect([log.length, ended]).toEqual([100, [false]]);
  });
});
