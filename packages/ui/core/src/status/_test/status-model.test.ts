/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { LogModel } from '../../log/log-model.js';
import { StatusModel, type StatusTimers } from '../status-model.js';

// The status in plain Node (status §1): its fade on an injected timer, the live region's text, tasks from two writers
// kept by id, its messages in the log.

/** Timers advanced by hand. */
function manualTimers() {
  let time = 0;
  let serial = 0;
  const waiting = new Map<number, { at: number; fn: () => void }>();
  const timers: StatusTimers = {
    setTimeout: (fn, ms) => {
      waiting.set(++serial, { at: time + ms, fn });
      return serial;
    },
    clearTimeout: (id) => void waiting.delete(id as number),
  };
  const advance = (ms: number) => {
    time += ms;
    for (const [id, t] of [...waiting]) {
      if (t.at > time) continue;
      waiting.delete(id);
      t.fn();
    }
  };
  return { timers, advance, pending: () => waiting.size };
}

describe('StatusModel messages', () => {
  it('shows a message until it fades; an error stays until dismissed', () => {
    const t = manualTimers();
    const status = new StatusModel({ timers: t.timers, fadeMs: 1000 });
    status.post('Loaded notes', 'success');
    expect(status.current.value).toMatchObject({ text: 'Loaded notes', kind: 'success' });
    t.advance(999);
    expect(status.current.value).toBeDefined();
    t.advance(1);
    expect(status.current.value).toBeUndefined();
    const error = status.post('Could not load', 'error');
    t.advance(60_000);
    expect(status.current.value?.id).toBe(error.id);
    status.dismiss(error.id + 1);
    expect(status.current.value?.id).toBe(error.id);
    status.dismiss(error.id);
    expect(status.current.value).toBeUndefined();
  });

  it('keeps a message’s actions; a run dismisses it unless the run posts again (status §1)', () => {
    const t = manualTimers();
    const status = new StatusModel({ timers: t.timers });
    const runs: string[] = [];
    const m = status.post('Could not load 9XYZ', 'error', {
      detail: 'Check the id.',
      actions: [
        { label: 'Retry', run: () => runs.push('retry') },
        { label: 'Again', run: () => void status.post('Could not load 9XYZ (attempt 2)', 'error') },
      ],
    });
    expect(m.actions?.map((a) => a.label)).toEqual(['Retry', 'Again']);
    expect(status.current.value?.detail).toBe('Check the id.');
    t.advance(60_000);
    expect(status.current.value?.id).toBe(m.id);
    m.actions![1].run!();
    expect(status.current.value?.text).toBe('Could not load 9XYZ (attempt 2)');
    const n = status.post('x', 'error', { actions: [{ label: 'Retry', run: () => runs.push('retry') }] });
    n.actions![0].run!();
    expect(runs).toEqual(['retry']);
    expect(status.current.value).toBeUndefined();
    // No actions given: none kept.
    expect(status.post('y').actions).toBeUndefined();
  });

  it('restarts the fade for a newer message; the older one fading does not hide it', () => {
    const t = manualTimers();
    const status = new StatusModel({ timers: t.timers, fadeMs: 1000 });
    status.post('a');
    t.advance(800);
    status.post('b');
    t.advance(800);
    expect(status.current.value?.text).toBe('b');
    t.advance(200);
    expect(status.current.value).toBeUndefined();
    expect(t.pending()).toBe(0);
  });

  it('says each message, a repeat again (a no-break space), and announces without showing or logging', () => {
    const status = new StatusModel({ timers: manualTimers().timers });
    status.post('Colored the layer', 'info', { detail: '12 ms' });
    expect(status.spoken.value).toBe('Colored the layer');
    status.post('Colored the layer');
    expect(status.spoken.value).toBe('Colored the layer ');
    status.announce('3 items selected');
    expect(status.spoken.value).toBe('3 items selected');
    expect(status.current.value?.text).toBe('Colored the layer');
    status.log.flush();
    expect(status.log.entries.value.map((e) => e.text)).toEqual(['Colored the layer', 'Colored the layer']);
    expect(status.log.entries.value[0]).toMatchObject({ detail: '12 ms' });
    expect(status.log.entries.value[0].source).toBeUndefined();
  });

  it('a message shown, not said (`spoken: false`): its part said the same words, one path speaks', () => {
    const status = new StatusModel({ timers: manualTimers().timers });
    status.post('Undo: ⌘Z again.', 'info', { spoken: false });
    expect(status.current.value?.text).toBe('Undo: ⌘Z again.');
    expect(status.spoken.value).toBe('');
    status.log.flush();
    expect(status.log.entries.value.map((e) => e.text)).toEqual(['Undo: ⌘Z again.']);
  });

  it('writes into a log it is given, after what was written before', () => {
    const log = new LogModel();
    const status = new StatusModel({ log, timers: manualTimers().timers });
    log.write({ text: 'Created 5', source: 'Transforms' });
    status.post('b');
    status.post('c', 'warning');
    log.flush();
    expect(log.entries.value.map((e) => e.text)).toEqual(['Created 5', 'b', 'c']);
    log.setSource(null);
    expect(log.filtered.value.map((e) => e.text)).toEqual(['b', 'c']);
  });

  it('shows and says a message without logging it (`log: false`: logged already, or a cancel)', () => {
    const log = new LogModel({ now: () => 1234 });
    const status = new StatusModel({ log, timers: manualTimers().timers });
    const m = status.post('Cancelled loading archive · nothing changed', 'info', { log: false });
    // the log's clock (injected), not the wall's
    expect(m.time).toBe(1234);
    const n = status.post('Could not load', 'error', { log: false, detail: 'Check the id.' });
    expect(status.current.value).toMatchObject({ text: 'Could not load', detail: 'Check the id.' });
    expect(status.spoken.value).toBe('Could not load');
    expect(m.id).toBeLessThan(0);
    expect(n.id).not.toBe(m.id);
    expect(log.save()).toEqual([]);
    status.dismiss(n.id);
    expect(status.current.value).toBeUndefined();
  });

  it('clears its fade when retired', () => {
    const t = manualTimers();
    const status = new StatusModel({ timers: t.timers });
    status.post('a');
    expect(t.pending()).toBe(1);
    status.retire();
    expect(t.pending()).toBe(0);
  });
});

describe('StatusModel tasks', () => {
  it('keeps a task put one by one when another source sets its own, until it is removed', () => {
    const status = new StatusModel();
    const ids = () => status.tasks.value.map((t) => t.id);
    status.putTask({ id: 'extension:video', label: 'Loading video export' });
    status.setTasks([{ id: '1', label: 'Downloading' }]);
    expect(ids()).toEqual(['1', 'extension:video']);
    status.setTasks([]);
    expect(ids()).toEqual(['extension:video']);
    status.removeTask('extension:video');
    status.setTasks([{ id: '2', label: 'Parsing' }]);
    expect(ids()).toEqual(['2']);
  });

  it('tells a task by id on its progress, and the ids only when they change; overlay tasks are not the line’s', () => {
    const status = new StatusModel();
    const one = status.task('1');
    const seen: (number | undefined)[] = [];
    const stopOne = one.listen!((t) => seen.push(t?.progress));
    let idsTold = 0;
    const stopIds = status.taskIds.listen!(() => idsTold++);
    status.setTasks([
      { id: '1', label: 'Loading', progress: 0 },
      { id: 'x', label: 'Export', overlay: true },
    ]);
    expect(status.taskIds.value).toEqual(['1']);
    expect(idsTold).toBe(1);
    for (let i = 1; i <= 3; i++) status.setTasks([{ id: '1', label: 'Loading', progress: i / 10 }]);
    expect(idsTold).toBe(1);
    expect(seen).toEqual([0, 0.1, 0.2, 0.3]);
    status.setTasks([]);
    expect(one.value).toBeUndefined();
    expect(idsTold).toBe(2);
    stopOne();
    stopIds();
  });

  it('replaces a put task in place', () => {
    const status = new StatusModel();
    status.putTask({ id: 'a', label: 'A' });
    status.putTask({ id: 'b', label: 'B' });
    status.putTask({ id: 'a', label: 'A', progress: 0.5 });
    expect(status.tasks.value.map((t) => [t.id, t.progress])).toEqual([
      ['a', 0.5],
      ['b', undefined],
    ]);
  });

  describe('a task’s wait (`taskWaitMs`)', () => {
    const make = () => {
      const t = manualTimers();
      const status = new StatusModel({ timers: t.timers, taskWaitMs: 500 });
      let told = 0;
      for (const s of [status.tasks, status.taskIds, status.taskTree, status.task('a'), status.spoken])
        (s as typeof status.tasks).listen!(() => told++);
      return { ...t, status, told: () => told };
    };

    it('one that ends before is never seen nor said; its progress meanwhile wakes nobody', () => {
      const { status, advance, told, pending } = make();
      status.setTasks([{ id: 'a', label: 'Loading' }]);
      for (let i = 0; i < 60; i++) {
        advance(8);
        status.setTasks([{ id: 'a', label: 'Loading', progress: i / 60 }]);
      }
      status.setTasks([]);
      expect(pending()).toBe(0);
      advance(1000);
      expect(told()).toBe(0);
      expect(status.spoken.value).toBe('');
    });

    it('past it, it shows with its parts as they are now, and is said once, not at its progress', () => {
      const { status, advance } = make();
      status.putTask({ id: 'a', label: 'Loading' });
      advance(400);
      status.putTask({ id: 'a.1', label: 'Parsing', parent: 'a' });
      status.putTask({ id: 'a', label: 'Loading', progress: 0.2 });
      expect(status.taskIds.value).toEqual([]);
      const said: string[] = [];
      status.spoken.listen!((x) => said.push(x));
      advance(100);
      expect(status.task('a').value?.progress).toBe(0.2);
      expect(status.parts('a').value).toEqual(['a.1']);
      for (let i = 3; i < 9; i++) {
        advance(100);
        status.putTask({ id: 'a', label: 'Loading', progress: i / 10 });
      }
      // the root ends first: its part, seen under it, is a root now and says nothing
      status.removeTask('a');
      expect(status.taskIds.value).toEqual(['a.1']);
      expect(said).toEqual(['Loading']);
    });

    it('each waits its own time; an id that ended waits anew', () => {
      const { status, advance } = make();
      status.putTask({ id: 'a', label: 'A' });
      advance(499);
      status.putTask({ id: 'b', label: 'B' });
      advance(1);
      expect(status.taskIds.value).toEqual(['a']);
      advance(499);
      expect(status.taskIds.value).toEqual(['a', 'b']);
      status.removeTask('a');
      status.putTask({ id: 'a', label: 'A' });
      expect(status.taskIds.value).toEqual(['b']);
    });

    it('a task on show stays so under a root that comes later; one held over the app is not said', () => {
      const { status, advance } = make();
      status.putTask({ id: 'a', label: 'Parsing' });
      status.putTask({ id: 'x', label: 'Export', overlay: true });
      advance(500);
      expect(status.spoken.value).toBe('Parsing');
      status.setTasks([
        { id: 'r', label: 'Loading' },
        { id: 'a', label: 'Parsing', parent: 'r' },
      ]);
      expect(status.taskIds.value).toEqual(['r']);
    });

    it('retired, no timer is left', () => {
      const { status, pending } = make();
      status.putTask({ id: 'a', label: 'A' });
      expect(pending()).toBe(1);
      status.retire();
      expect(pending()).toBe(0);
    });
  });
});
