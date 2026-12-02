/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Task } from '@molstar/core/task';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { afterAll, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import type { StructCommand } from '../../commands/types.js';
import type { StructPluginInternals } from '../../plugin.js';
import type { StructFeature } from '../../spec.js';
import { testStructPlugin } from '../../testing.js';
import type { StructTask } from '../tasks.js';

// Tasks (plugin › Reporting › Tasks): a run is a task with its progress, a group's runs its children, a host's own work
// through `runTask`, Cancel the run's signal. One plugin for the file.

/** A run's gate: the test opens it; an abort of the run's signal rejects it. */
let gate: { open(): void; started: Promise<void> } | undefined;
const gated = (signal: AbortSignal) =>
  new Promise<void>((resolve, reject) => {
    let started!: () => void;
    const s = new Promise<void>((r) => {
      started = r;
    });
    gate = { open: resolve, started: s };
    started();
    signal.addEventListener('abort', () => reject(new Error('aborted')), { once: true });
  });
const waitStarted = async () => {
  await vi.waitFor(
    () => {
      if (!gate) throw new Error('not yet');
    },
    { timeout: 10_000, interval: 0 },
  );
  await gate?.started;
};

/** The lane runs' gates by name: opened by the test, an abort rejects. */
const lanes = new Map<string, () => void>();
const lane = (id: string): StructCommand<{ name: string }> => ({
  id,
  title: id,
  category: 'Test',
  effect: 'output',
  params: () => ({ name: PD.Text('') }),
  run: (args, _ctx, signal) =>
    new Promise((resolve, reject) => {
      lanes.set(args.name, () => resolve({ message: args.name }));
      signal.addEventListener('abort', () => reject(new Error('aborted')), { once: true });
    }),
});
const opened = async (name: string) => {
  await vi.waitFor(
    () => {
      if (!lanes.has(name)) throw new Error('not yet');
    },
    { timeout: 10_000, interval: 0 },
  );
  expect(lanes.has(name)).toBe(true);
};

let plugin: StructPluginInternals;
let inside: Promise<unknown> | undefined;

const slow = (id: string, extra: Partial<StructCommand> = {}): StructCommand => ({
  id,
  title: `Slow ${id}`,
  category: 'Test',
  effect: 'read',
  async run(_args, _ctx, signal, options) {
    options.onProgress?.({ current: 1, max: 4, label: 'tile' });
    await gated(signal);
    return { message: 'done' };
  },
  ...extra,
});

const TasksTest: StructFeature = {
  id: 'tasks-test',
  title: 'Tasks test',
  commands: () => [
    slow('tasks-test.slow'),
    lane('tasks-test.a') as StructCommand,
    lane('tasks-test.x') as StructCommand,
    slow('tasks-test.stuck', { cancellable: false }),
    {
      id: 'tasks-test.commit',
      title: 'Compute inside',
      category: 'Test',
      effect: 'commit',
      async run() {
        inside = plugin.runTask('Inner', async () => 'inner');
        await inside;
        return { changed: false };
      },
    },
  ],
};

const list = () => plugin.models.tasks.list.value;
const only = (): StructTask => {
  expect(list()).toHaveLength(1);
  return list()[0];
};

beforeAll(async () => {
  plugin = (await testStructPlugin({ features: [TasksTest] })) as StructPluginInternals;
  // `runTask`'s work chunk loads on first use (a dynamic import, real time): the tests that wait a few microtasks for
  // a host task's work to start need it loaded, whichever test a shuffled order runs first
  await plugin.runTask('Warm up', async () => 0);
});
afterAll(() => plugin.dispose());
beforeEach(() => {
  lanes.clear();
  gate = undefined;
  inside = undefined;
});

describe('tasks', () => {
  it('a run is one task while it runs: its label, run id, progress; busy until it ends', async () => {
    const runs: number[] = [];
    const off = plugin.on('command', (e) => runs.push(e.run));
    expect(plugin.models.tasks.busy.value).toBe(false);
    const r = plugin.commands.run('tasks-test.slow');
    await waitStarted();
    const t = only();
    expect(t).toMatchObject({
      label: 'Slow tasks-test.slow',
      cancellable: true,
      progress: { current: 1, max: 4, label: 'tile' },
    });
    expect(t.id).toBe(`run:${t.run}`);
    expect(plugin.models.tasks.byId.get(t.id)).toBe(t);
    expect(plugin.models.tasks.busy.value).toBe(true);
    gate?.open();
    expect(await r).toMatchObject({ ok: true });
    off();
    expect(runs).toEqual([t.run]);
    expect(list()).toEqual([]);
    expect(plugin.models.tasks.busy.value).toBe(false);
  });

  it('F-LOG-3: Cancel aborts the run’s signal: the run ends `aborted`, its task gone', async () => {
    const r = plugin.commands.run('tasks-test.slow');
    await waitStarted();
    expect(plugin.models.tasks.cancel(only().id)).toBe(true);
    expect(await r).toMatchObject({ ok: false, code: 'aborted' });
    expect(list()).toEqual([]);
  });

  it('Cancel aborts its own run: X#1 started after A, not X#2 queued behind it', async () => {
    const a = plugin.commands.run('tasks-test.a', { name: 'a' });
    await opened('a');
    const x1 = plugin.commands.run('tasks-test.x', { name: 'x1' });
    const x2 = plugin.commands.run('tasks-test.x', { name: 'x2' });
    lanes.get('a')?.();
    expect(await a).toMatchObject({ ok: true });
    await opened('x1');
    const task = list().find((t) => t.label === 'tasks-test.x');
    expect(task).toBeDefined();
    expect(plugin.models.tasks.cancel(task!.id)).toBe(true);
    expect(await x1).toMatchObject({ ok: false, code: 'aborted' });
    await opened('x2');
    lanes.get('x2')?.();
    expect(await x2).toMatchObject({ ok: true, message: 'x2' });
  });

  it('a command that cannot be cancelled says so: no Cancel', async () => {
    const r = plugin.commands.run('tasks-test.stuck');
    await waitStarted();
    expect(only().cancellable).toBe(false);
    expect(plugin.models.tasks.cancel(only().id)).toBe(false);
    gate?.open();
    expect(await r).toMatchObject({ ok: true });
  });

  it('a group is a task, its runs its children; a child’s Cancel aborts the root', async () => {
    const r = plugin.commands.group('Two steps', async ({ run }) => {
      await run('tasks-test.slow');
    });
    await waitStarted();
    const [group, child] = list();
    expect(group).toMatchObject({ label: 'Two steps', cancellable: true });
    expect(child).toMatchObject({ label: 'Slow tasks-test.slow', parent: group.id });
    expect(plugin.models.tasks.children(group.id)).toEqual([child]);
    expect(plugin.models.tasks.cancel(child.id)).toBe(true);
    expect(await r).toMatchObject({ ok: false, code: 'aborted' });
    expect(list()).toEqual([]);
  });

  it('engine work during a lane run is its child; outside any run a root that cannot stop', async () => {
    const tasks = plugin.tasks;
    tasks.engine([{ id: 7, label: 'Parse', message: '', progress: 'indeterminate' }]);
    expect(only()).toMatchObject({ id: 'engine:7', label: 'Parse', cancellable: false, progress: 'indeterminate' });
    tasks.engine([{ id: 7, label: 'Parse', message: '', progress: { current: 2, max: 3 } }]);
    expect(only().progress).toEqual({ current: 2, max: 3 });
    tasks.engine([]);
    expect(list()).toEqual([]);
  });
});

describe('runTask', () => {
  it('a host’s work is a task with its progress; it resolves with the work’s value', async () => {
    let seen: StructTask | undefined;
    const v = await plugin.runTask('Compute', async (ctx) => {
      ctx.progress({ current: 3, max: 10 });
      seen = only();
      return 42;
    });
    expect(v).toBe(42);
    expect(seen).toMatchObject({ label: 'Compute', cancellable: true, progress: { current: 3, max: 10 } });
    expect(seen?.parent).toBeUndefined();
    expect(list()).toEqual([]);
  });

  it('called inside a command run it nests under the run', async () => {
    let nested: StructTask[] = [];
    const off = plugin.models.tasks.list.listen((l) => {
      if (l.length === 2) nested = [...l];
    });
    expect(await plugin.commands.run('tasks-test.commit')).toMatchObject({ ok: true });
    off();
    expect(await inside).toBe('inner');
    expect(nested[1]).toMatchObject({ label: 'Inner', parent: nested[0].id, run: nested[0].run });
  });

  it('Cancel and the caller’s signal abort it: it rejects `aborted`, never logged as an error', async () => {
    const work = (ctx: { signal: AbortSignal }) => gated(ctx.signal);
    const a = plugin.runTask('Cancelled', work);
    await waitStarted();
    plugin.models.tasks.cancel(only().id);
    await expect(a).rejects.toMatchObject({ code: 'struct.task.aborted' });
    gate = undefined;
    const ac = new AbortController();
    const b = plugin.runTask('Aborted', work, { signal: ac.signal });
    await waitStarted();
    ac.abort();
    await expect(b).rejects.toMatchObject({ code: 'struct.task.aborted' });
    const failed = plugin.issues.value.filter((i) => i.code === 'struct.task.failed').map((i) => i.message);
    expect(failed.filter((m) => m.includes('Cancelled') || m.includes('Aborted'))).toEqual([]);
    expect(list()).toEqual([]);
  });

  it('a host task’s parts nest under it by its id; Cancel at a part or at the parent aborts the whole tree', async () => {
    const tree = () => {
      let part: Promise<unknown> | undefined;
      const parent = plugin.runTask('Loading 4HHB', (ctx) => {
        part = plugin.runTask(
          'Parsing',
          (p) => new Promise((_, reject) => p.signal.addEventListener('abort', () => reject(new Error('aborted')))),
          {
            parent: ctx.id,
          },
        );
        return new Promise((_, reject) => ctx.signal.addEventListener('abort', () => reject(new Error('aborted'))));
      });
      return { parent, part: () => part };
    };
    for (const at of ['part', 'parent'] as const) {
      const t = tree();
      await vi.waitFor(
        () => {
          if (list().length < 2) throw new Error('not yet');
        },
        { timeout: 10_000, interval: 0 },
      );
      const [root, part] = list();
      expect(root).toMatchObject({ label: 'Loading 4HHB', cancellable: true });
      expect(root.parent).toBeUndefined();
      expect(part).toMatchObject({ label: 'Parsing', parent: root.id });
      expect(plugin.models.tasks.children(root.id).map((c) => c.label)).toEqual(['Parsing']);
      expect(plugin.models.tasks.cancel(at === 'part' ? part.id : root.id)).toBe(true);
      await expect(t.parent).rejects.toMatchObject({ code: 'struct.task.aborted' });
      await expect(t.part()).rejects.toMatchObject({ code: 'struct.task.aborted' });
      expect(list()).toEqual([]);
    }
  });

  it('a failure rejects with its error and is logged with the task’s label', async () => {
    await expect(
      plugin.runTask('Broken', async () => {
        throw new Error('no data');
      }),
    ).rejects.toThrow('no data');
    const issue = plugin.issues.value.find((i) => i.code === 'struct.task.failed');
    expect(issue).toMatchObject({ code: 'struct.task.failed', severity: 'error' });
    expect(issue?.message).toContain('Broken');
  });

  it('a core Task: its progress is the task’s, Cancel requests its abort', async () => {
    const value = await plugin.runTask(
      Task.create('Core work', async (ctx) => {
        await ctx.update({ message: 'half', current: 1, max: 2, isIndeterminate: false });
        return 'ok';
      }),
    );
    expect(value).toBe('ok');

    let resume!: () => void;
    const paused = new Promise<void>((r) => {
      resume = r;
    });
    const t = plugin.runTask(
      Task.create('Long work', async (ctx) => {
        await ctx.update({ message: 'start', canAbort: true });
        await paused;
        await ctx.update({ message: 'next', canAbort: true });
        return 'never';
      }),
    );
    await vi.waitFor(
      () => {
        if (!list().length) throw new Error('not yet');
      },
      { timeout: 10_000, interval: 0 },
    );
    expect(only()).toMatchObject({ label: 'Long work' });
    plugin.models.tasks.cancel(only().id);
    resume();
    await expect(t).rejects.toMatchObject({ code: 'struct.task.aborted' });
  });

  it('a core Task cancelled before it reported anything stops at its next update', async () => {
    let resume!: () => void;
    const paused = new Promise<void>((r) => {
      resume = r;
    });
    const t = plugin.runTask(
      Task.create('Quiet work', async (ctx) => {
        await paused;
        await ctx.update({ message: 'now', canAbort: true });
        return 'never';
      }),
    );
    expect(plugin.models.tasks.cancel(only().id)).toBe(true);
    resume();
    await expect(t).rejects.toMatchObject({ code: 'struct.task.aborted' });
    expect(list()).toEqual([]);
  });

  it('progress is written in place, told once a microtask', async () => {
    const seen: number[] = [];
    const done = plugin.runTask('Counting', async (ctx) => {
      const off = plugin.models.tasks.byId.key(only().id).listen((t) => {
        const p = t?.progress;
        if (p && p !== 'indeterminate') seen.push(p.current);
      });
      for (let i = 1; i <= 5; i++) ctx.progress({ current: i, max: 5 });
      await Promise.resolve();
      off();
    });
    await done;
    expect(seen).toEqual([5]);
  });
});
