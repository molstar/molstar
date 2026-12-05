/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { Task } from '@molstar/core/task';
import { PluginCommand, PluginCommandManager } from '@molstar/plugin/command';
import { PluginPendingWork } from '@molstar/plugin/util/pending-work';
import { TaskManager } from '@molstar/plugin/util/task-manager';

// The engine's counts of pending work (`PluginContext.pendingWork`); each source's use in a whole engine is tested by
// the headless plugin's settle tests.

describe('PluginPendingWork', () => {
  it('counts begun work until done (idempotent), telling each change', () => {
    const work = new PluginPendingWork();
    let changes = 0;
    const off = work.onChange(() => changes++);
    const done = work.begin('focus', 'focus representation');
    expect(work.count).toBe(1);
    expect(work.list()).toEqual([{ kind: 'focus', label: 'focus representation' }]);
    done();
    done();
    expect(work.count).toBe(0);
    expect(changes).toBe(2);
    off();
    work.begin('task', 'x');
    expect(changes).toBe(2);
  });

  it('tracks a promise and schedules immediates and timers, counted until they ran or were cancelled', async () => {
    const work = new PluginPendingWork();
    await work.track('streaming', 'read', Promise.resolve(1));
    expect(work.count).toBe(0);
    await expect(work.track('streaming', 'read', Promise.reject(new Error('x')))).rejects.toThrow('x');
    expect(work.count).toBe(0);

    let ran = 0;
    work.schedule('immediate', () => ran++);
    const cancel = work.schedule('timer', () => ran++, 60_000);
    expect(work.list().map((e) => `${e.kind}: ${e.label}`)).toEqual(['scheduled: immediate', 'scheduled: timer']);
    await new Promise((r) => setTimeout(r, 0));
    expect(ran).toBe(1);
    cancel();
    expect(work.count).toBe(0);
  });
});

describe('the task and command managers count their work in flight', () => {
  it('TaskManager.runningCount, nested runs included', async () => {
    const work = new PluginPendingWork();
    const tasks = new TaskManager(work);
    let inner = 0;
    await tasks.run(
      Task.create('outer', async () => {
        await tasks.run(
          Task.create('inner', async () => {
            inner = tasks.runningCount;
            expect(work.list().map((e) => e.label)).toEqual(['outer', 'inner']);
          }),
        );
      }),
    );
    expect(inner).toBe(2);
    expect(tasks.runningCount).toBe(0);
    expect(work.count).toBe(0);
  });

  it('PluginCommandManager.inFlight from dispatch to resolve, rejections included', async () => {
    const work = new PluginPendingWork();
    const commands = new PluginCommandManager(work);
    const ok = PluginCommand<{}>();
    const fails = PluginCommand<{}>();
    commands.subscribe(ok, async () => {});
    commands.subscribe(fails, async () => {
      throw new Error('no');
    });
    const a = commands.dispatch(ok, {});
    const b = commands.dispatch(fails, {}).catch(() => 'rejected');
    // a command with no action resolves at once and is not counted
    const none = commands.dispatch(PluginCommand<{}>(), {});
    expect(commands.inFlight).toBe(2);
    // counted by the command's id
    expect(work.list()).toEqual([
      { kind: 'command', label: ok.id },
      { kind: 'command', label: fails.id },
    ]);
    await Promise.all([a, none]);
    expect(await b).toBe('rejected');
    expect(commands.inFlight).toBe(0);
    expect(work.count).toBe(0);
  });
});
