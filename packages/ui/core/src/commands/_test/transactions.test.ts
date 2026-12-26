/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Optimistic transactions (commands §4.8): latest per key, one send in flight, one step, settle and rollback.

import { describe, expect, it } from 'vitest';
import { derive, State } from '@molstar/core/reactive';
import { CommandManager } from '../manager.js';
import type { CommandRun } from '../run-queue.js';
import { type TransactionHost, type TxSent, type TxSpec, Transactions } from '../transactions.js';

const flush = async () => {
  await new Promise((r) => setTimeout(r, 0));
};

/** A key over a state, its sends held until `resolve` (or applied at once with `auto`). */
function stub<T>(initial: T, auto = false) {
  const read = new State<T>(initial);
  const sends: { value: T; gesture: string }[] = [];
  const held: (() => void)[] = [];
  const outcome: { next: TxSent } = { next: { ok: true } };
  const send = (value: T, { gesture }: { gesture: string }) => {
    sends.push({ value, gesture });
    return new Promise<TxSent>((resolve) => {
      const done = () => {
        const r = outcome.next;
        if (r.ok) read.set(value);
        resolve(r);
      };
      if (auto) done();
      else held.push(done);
    });
  };
  const resolve = async () => {
    held.shift()?.();
    await flush();
  };
  return { read, sends, held, resolve, outcome, send };
}

function manager(host: Partial<TransactionHost> = {}) {
  const ended: { gesture: string; discard: boolean }[] = [];
  const tx = new Transactions({ endGesture: (gesture, o) => ended.push({ gesture, discard: o.discard }), ...host });
  return { tx, ended };
}

describe('transactions (commands §4.8)', () => {
  it('a drag of 60 updates sends the first and the last, one send in flight, one gesture end', async () => {
    const { tx, ended } = manager();
    const s = stub(0);
    const t = tx.begin({ key: 'k', read: s.read, send: s.send });
    expect(tx.state('k').value?.phase).toBe('open');
    for (let i = 1; i <= 60; i++) t.update(i);
    expect(s.sends.map((x) => x.value)).toEqual([1]);
    const done = t.commit();
    expect(tx.state('k').value?.phase).toBe('committing');
    await s.resolve();
    await s.resolve();
    expect(await done).toEqual({ ok: true });
    expect(s.sends.map((x) => x.value)).toEqual([1, 60]);
    expect(new Set(s.sends.map((x) => x.gesture)).size).toBe(1);
    expect(ended).toEqual([{ gesture: t.gesture, discard: false }]);
    expect(tx.state('k').value).toBeUndefined();
    expect(tx.pending.value).toBe(0);
  });

  it('dropped (what it edits is another): nothing sent after, nothing put back, no step, the rest of the press nothing', async () => {
    const { tx, ended } = manager();
    const s = stub(0);
    const other = stub(0);
    const t = tx.begin({ key: 'cell:a/x', read: s.read, send: s.send });
    const released = tx.begin({ key: 'cell:b/x', read: s.read, send: s.send });
    const kept = tx.begin({ key: 'setting:x', read: other.read, send: other.send });
    t.update(1);
    t.update(2);
    released.update(3);
    released.update(4);
    const done = released.commit();
    tx.drop((key) => key.startsWith('cell:'));
    expect([t.phase, released.phase, kept.phase]).toEqual(['cancelled', 'cancelled', 'open']);
    expect([tx.has('cell:a/x'), tx.state('cell:a/x').value, tx.pending.value]).toEqual([false, undefined, 1]);
    await s.resolve();
    await s.resolve();
    t.update(5);
    expect(await t.commit()).toMatchObject({ ok: false, phase: 'cancelled' });
    expect(await done).toMatchObject({ ok: false, phase: 'cancelled' });
    expect(await t.outcome).toMatchObject({ ok: false, phase: 'cancelled' });
    expect(s.sends.map((x) => x.value)).toEqual([1, 3]);
    expect(ended).toEqual([
      { gesture: t.gesture, discard: true },
      { gesture: released.gesture, discard: true },
    ]);
    // the next press is one of its own
    const again = tx.begin({ key: 'cell:a/x', read: s.read, send: s.send });
    again.update(7);
    expect(s.sends.at(-1)!.value).toBe(7);
  });

  it('shows the optimistic value at once; a settle to an equal value tells nothing; a rollback is one flush', async () => {
    const { tx } = manager();
    const s = stub(0);
    // a reader that never heard of transactions: the composed value (committed ⊕ pending)
    const slot = tx.value('k');
    const composed = derive([s.read, slot, tx.revision], (c) => (tx.has('k') ? (slot.value as number) : c));
    const seen: number[] = [];
    const stop = composed.listen((v) => seen.push(v));
    const t = tx.begin({ key: 'k', read: s.read, send: s.send });
    t.update(5);
    expect(seen).toEqual([5]);
    const done = t.commit();
    await s.resolve();
    await done;
    // settle: the read-back equals the optimistic value: nothing told
    expect(seen).toEqual([5]);

    s.outcome.next = { ok: false, message: 'No.' };
    const failures: string[] = [];
    tx.failures.subscribe((f) => failures.push(`${f.key}: ${f.reason}`));
    const t2 = tx.begin({ key: 'k', read: s.read, send: s.send });
    t2.update(9);
    expect(seen).toEqual([5, 9]);
    await s.resolve();
    // rolled back in one flush: the reader is told once, with the committed value
    expect(seen).toEqual([5, 9, 5]);
    expect(t2.phase).toBe('failed');
    expect(tx.state('k').value).toMatchObject({ phase: 'failed', reason: 'No.' });
    expect(failures).toEqual(['k: No.']);
    expect(await t2.commit()).toEqual({ ok: false, phase: 'failed', reason: 'No.' });
    stop();
  });

  it('cancel of a live transaction sends base within its gesture (discarded); of a non-live one, nothing', async () => {
    const { tx, ended } = manager();
    const s = stub(1, true);
    const t = tx.begin({ key: 'k', read: s.read, send: s.send });
    t.update(2);
    t.update(3);
    await flush();
    const out = await t.cancel();
    expect(out).toEqual({ ok: false, phase: 'cancelled', reason: 'Cancelled.' });
    expect(s.sends.map((x) => x.value)).toEqual([2, 3, 1]);
    expect(new Set(s.sends.map((x) => x.gesture))).toEqual(new Set([t.gesture]));
    expect(ended).toEqual([{ gesture: t.gesture, discard: true }]);

    const n = stub(1, true);
    const u = tx.begin({ key: 'n', read: n.read, send: n.send, live: false });
    u.update(4);
    expect(n.sends).toEqual([]);
    await u.cancel();
    expect(n.sends).toEqual([]);
    expect(tx.has('n')).toBe(false);
  });

  it('validates at commit: an empty choice is allowed mid-way, refused at the end, and a valid end commits', async () => {
    const { tx } = manager();
    const s = stub<readonly string[]>(['a'], true);
    const spec: TxSpec<readonly string[]> = {
      key: 'reprs',
      read: s.read,
      send: s.send,
      live: false,
      validate: (v) => (v.length ? undefined : 'Keep one.'),
    };
    const t = tx.begin(spec);
    t.update([]);
    expect(tx.optimistic.get('reprs')).toEqual([]);
    expect(await t.commit()).toEqual({ ok: false, phase: 'failed', reason: 'Keep one.' });
    expect(s.sends).toEqual([]);
    expect(tx.state('reprs').value?.reason).toBe('Keep one.');

    const t2 = tx.begin(spec);
    t2.update([]);
    t2.update(['b']);
    expect(await t2.commit()).toEqual({ ok: true });
    expect(s.sends.map((x) => x.value)).toEqual([['b']]);
    expect(s.read.value).toEqual(['b']);
    // the next edit of the key clears the reason
    expect(tx.state('reprs').value).toBeUndefined();
  });

  it('a begin on an open key commits the old one first; retire cancels every one and sends nothing more', async () => {
    const { tx } = manager();
    const s = stub(0, true);
    const a = tx.begin({ key: 'k', read: s.read, send: s.send, live: false });
    a.update(1);
    const b = tx.begin({ key: 'k', read: s.read, send: s.send, live: false });
    expect(a.phase).toBe('committing');
    await flush();
    expect(a.phase).toBe('settled');
    expect(s.sends.map((x) => x.value)).toEqual([1]);
    expect(b.phase).toBe('open');
    b.update(2);
    const c = tx.begin({ key: 'other', read: s.read, send: s.send, live: false });
    c.update(3);
    tx.retire();
    expect(tx.pending.value).toBe(0);
    expect(await b.commit()).toMatchObject({ ok: false, phase: 'cancelled' });
    expect(s.sends.map((x) => x.value)).toEqual([1]);
    expect(tx.has('k')).toBe(false);
  });

  it('a second press while the first one commits takes its value as base: cancelling it keeps the first one’s', async () => {
    const { tx } = manager();
    const s = stub(0);
    const a = tx.begin({ key: 'k', read: s.read, send: s.send });
    a.update(5);
    void a.commit();
    // the first one's send still in flight: the read still says 0
    const b = tx.begin({ key: 'k', read: s.read, send: s.send });
    expect(b.base).toBe(5);
    b.update(7);
    await s.resolve();
    await s.resolve();
    const out = b.cancel();
    await flush();
    await s.resolve();
    await out;
    expect(s.sends.map((x) => x.value)).toEqual([5, 7, 5]);
    expect(s.read.value).toBe(5);
  });

  it('a retire while a commit drains ends it cancelled, never failed afterwards', async () => {
    const { tx } = manager();
    const s = stub(0);
    const t = tx.begin({ key: 'k', read: s.read, send: s.send });
    t.update(1);
    const done = t.commit();
    tx.retire();
    s.outcome.next = { ok: false, message: 'late' };
    await s.resolve();
    expect(await done).toMatchObject({ ok: false, phase: 'cancelled' });
    expect(await t.outcome).toMatchObject({ phase: 'cancelled' });
    expect(t.phase).toBe('cancelled');
  });

  it('a cancel says its phase: committing until it ends', async () => {
    const { tx } = manager();
    const s = stub(0);
    const t = tx.begin({ key: 'k', read: s.read, send: s.send });
    t.update(1);
    void t.cancel();
    expect(tx.state('k').value?.phase).toBe('committing');
    await s.resolve();
    await s.resolve();
  });

  it('under and idle follow a subject’s keys', async () => {
    const { tx } = manager();
    const s = stub(0);
    const under = tx.under('cell:a/');
    expect(under.value).toBe(false);
    const t = tx.begin({ key: 'cell:a/visible', read: s.read, send: s.send });
    expect(under.value).toBe(true);
    expect(tx.under('cell:b/').value).toBe(false);
    t.update(1);
    let idle = false;
    void tx.idle('cell:a/visible').then(() => {
      idle = true;
    });
    void t.commit();
    await flush();
    expect(idle).toBe(false);
    await s.resolve();
    expect(idle).toBe(true);
    expect(under.value).toBe(false);
  });
});

describe('a key as a field (commands §4.8)', () => {
  it('a drag is one step, shown at once; a failed one goes back and says why, until the next', async () => {
    const { tx, ended } = manager();
    const s = stub(0);
    const f = tx.field({ key: 'k', read: s.read, send: s.send });
    f.gesture.begin();
    f.onChange(1);
    f.onChange(2);
    expect([f.value.value, f.busy.value]).toEqual([2, false]);
    f.gesture.commit();
    expect(f.busy.value).toBe(true);
    await s.resolve();
    await s.resolve();
    await flush();
    expect([f.value.value, f.busy.value, ended.map((e) => e.discard)]).toEqual([2, false, [false]]);
    s.outcome.next = { ok: false, message: 'No.' };
    f.onChange(3);
    f.gesture.commit();
    expect(f.value.value).toBe(3);
    await s.resolve();
    await flush();
    expect([f.value.value, f.failed.value]).toEqual([2, 'No.']);
    s.outcome.next = { ok: true };
    f.onChange(4);
    f.gesture.commit();
    expect(f.failed.value).toBeUndefined();
    await s.resolve();
    await flush();
  });
});

describe('an edit on its way (commands §4.8)', () => {
  /** A paint held until `paint`. */
  function painting() {
    let go = () => {};
    let asked = 0;
    return {
      painted: () => {
        asked++;
        return new Promise<void>((r) => (go = r));
      },
      paint: async () => {
        go();
        await flush();
      },
      get asked() {
        return asked;
      },
    };
  }
  /** A send that stops with its signal, or (`deaf`) does not read it. */
  const stopping = (s: ReturnType<typeof stub<number>>, deaf = false): TxSpec<number>['send'] => {
    return (v, o) =>
      deaf
        ? s.send(v, o)
        : Promise.race([
            s.send(v, o),
            new Promise<TxSent>((r) =>
              o.signal.addEventListener('abort', () => {
                s.held.length = 0;
                r({ ok: false, message: 'aborted' });
              }),
            ),
          ]);
  };

  it('is shown, then painted, then sent: once a gesture while its sends are quick; the latest value', async () => {
    const p = painting();
    const { tx } = manager(p);
    const s = stub(0, true);
    const t = tx.begin({ key: 'k', read: s.read, send: s.send });
    t.update(1);
    t.update(2);
    await flush();
    expect([tx.optimistic.get('k'), s.sends]).toEqual([2, []]);
    await p.paint();
    expect(s.sends.map((x) => x.value)).toEqual([2]);
    t.update(3);
    expect(s.sends.map((x) => x.value)).toEqual([2, 3]);
    expect(p.asked).toBe(1);
    expect(await t.commit()).toEqual({ ok: true });
  });

  it('after a send longer than a frame the next one waits for the paint too', async () => {
    const p = painting();
    const { tx } = manager(p);
    const s = stub(0);
    const t = tx.begin({ key: 'k', read: s.read, send: s.send });
    t.update(1);
    await p.paint();
    t.update(2);
    await new Promise((r) => setTimeout(r, 25));
    await s.resolve();
    expect([p.asked, s.sends.length]).toEqual([2, 1]);
    await p.paint();
    expect(s.sends.map((x) => x.value)).toEqual([1, 2]);
    await s.resolve();
    await t.commit();
  });

  it('pressed again before it landed: stopped, nothing sent, no step; its caller told it was cancelled', async () => {
    const { tx, ended } = manager();
    const s = stub(0);
    const spec = { key: 'k', read: s.read, send: stopping(s) };
    const first = tx.edit(spec, 1);
    const second = tx.edit(spec, 0);
    expect(tx.optimistic.get('k')).toBe(0);
    expect(await second).toEqual({ ok: true });
    expect(await first).toMatchObject({ ok: false, phase: 'cancelled' });
    expect(s.sends.map((x) => x.value)).toEqual([1]);
    expect(ended).toEqual([{ gesture: s.sends[0].gesture, discard: true }]);
    expect(tx.state('k').value).toBeUndefined();
  });

  it('pressed again where it cannot be stopped: the value sent after, in one gesture, no step', async () => {
    const { tx, ended } = manager();
    const s = stub(0);
    const spec = { key: 'k', read: s.read, send: stopping(s, true) };
    void tx.edit(spec, 1);
    const second = tx.edit(spec, 0);
    await flush();
    expect(s.sends.map((x) => x.value)).toEqual([1]);
    await s.resolve();
    await s.resolve();
    expect(await second).toEqual({ ok: true });
    expect(s.sends.map((x) => x.value)).toEqual([1, 0]);
    expect(new Set(s.sends.map((x) => x.gesture)).size).toBe(1);
    expect(ended.map((e) => e.discard)).toEqual([true]);
  });

  it('a third press, on again; and another value: one step', async () => {
    const { tx, ended } = manager();
    const s = stub(0);
    const spec = { key: 'k', read: s.read, send: stopping(s) };
    void tx.edit(spec, 1);
    void tx.edit(spec, 0);
    const third = tx.edit(spec, 2);
    await flush();
    await s.resolve();
    expect(await third).toEqual({ ok: true });
    expect([s.sends.map((x) => x.value), s.read.value]).toEqual([[1, 2], 2]);
    expect(ended.map((e) => e.discard)).toEqual([false]);
  });

  it('written over between its last send and its release: sent again, once; what the engine made of it is not that', async () => {
    const { tx, ended } = manager();
    const s = stub(0, true);
    // (the engine keeps half of what it is given)
    const send: typeof s.send = async (v, o) => {
      const r = await s.send(v, o);
      s.read.set(v / 2);
      return r;
    };
    const drag = async (between: () => void) => {
      const t = tx.begin({ key: 'k', read: s.read, send });
      t.update(8);
      await flush();
      between();
      expect(await t.commit()).toEqual({ ok: true });
      return s.sends.splice(0).map((x) => x.value);
    };
    expect(await drag(() => {})).toEqual([8]);
    s.read.set(0);
    expect(await drag(() => s.read.set(3))).toEqual([8, 8]);
    expect(s.read.value).toBe(4);
    expect(ended.map((e) => e.discard)).toEqual([false, false]);
  });

  it('the same value again while the first is refused is sent again, and says why', async () => {
    const { tx } = manager();
    const s = stub(0);
    s.outcome.next = { ok: false, message: 'No.' };
    void tx.edit({ key: 'k', read: s.read, send: s.send }, 1);
    const second = tx.edit({ key: 'k', read: s.read, send: s.send }, 1);
    await s.resolve();
    await s.resolve();
    expect(await second).toEqual({ ok: false, phase: 'failed', reason: 'No.' });
    expect(tx.state('k').value).toMatchObject({ phase: 'failed', reason: 'No.' });
    expect(tx.has('k')).toBe(false);
  });

  it('cancelled on its way: stopped, else waited for and put back; the key says it is cancelling', async () => {
    for (const deaf of [false, true]) {
      const { tx, ended } = manager();
      const s = stub(0);
      const t = tx.begin({ key: 'k', read: s.read, send: stopping(s, deaf) });
      t.update(1);
      void t.commit();
      const out = t.cancel();
      expect(tx.state('k').value).toMatchObject({ phase: 'committing', cancelling: true });
      if (deaf) {
        await s.resolve();
        await s.resolve();
      }
      expect(await out).toEqual({ ok: false, phase: 'cancelled', reason: 'Cancelled.' });
      expect(s.sends.map((x) => x.value)).toEqual(deaf ? [1, 0] : [1]);
      expect(s.read.value).toBe(0);
      expect(ended.map((e) => e.discard)).toEqual([true]);
    }
  });

  it('cancelled while it waits for its paint: nothing sent, no step to end', async () => {
    const p = painting();
    const { tx, ended } = manager(p);
    const s = stub(0);
    const t = tx.begin({ key: 'k', read: s.read, send: s.send });
    t.update(1);
    const out = t.cancel();
    await p.paint();
    expect(await out).toMatchObject({ phase: 'cancelled' });
    expect([s.sends, ended]).toEqual([[], []]);
  });

  it('says its run, found by the gesture, while it is released; not while it is held', async () => {
    const runs = new State<readonly CommandRun<unknown>[]>([]);
    const { tx } = manager({ runs });
    const s = stub(0);
    const t = tx.begin({ key: 'k', read: s.read, send: s.send });
    t.update(1);
    const run = { gesture: t.gesture, id: 1 } as CommandRun<unknown>;
    runs.set([run]);
    expect(tx.state('k').value?.run).toBeUndefined();
    void t.commit();
    expect(tx.state('k').value?.run).toBe(run);
    const next = { ...run, progress: { current: 1, max: 2 } };
    runs.set([next]);
    expect(tx.state('k').value?.run).toBe(next);
    await s.resolve();
    expect(tx.state('k').value).toBeUndefined();
  });
});

describe('the manager’s transactions (commands §4.6, §4.8)', () => {
  it('endGesture reaches the host; Undo during an open drag cancels it, then undoes', async () => {
    const log: string[] = [];
    const value = new State(0);
    const m = new CommandManager<object>({
      context: new State<object>({}),
      formats: { get: () => undefined },
      endGesture: (g, o) => log.push(`end ${g.split(':')[0]}${o.discard ? ' discard' : ''}`),
    });
    m.register([
      {
        id: 'set',
        title: 'Set',
        category: 'T',
        run: (args, _c, _s, o) => {
          value.set((args as { v: number }).v);
          log.push(`set ${(args as { v: number }).v} ${o?.gesture ? 'gesture' : ''}`.trim());
          return { changed: true };
        },
      },
      {
        id: 'undo',
        title: 'Undo',
        category: 'T',
        effect: 'history',
        run: () => {
          log.push(`undo at ${value.value}`);
          return {};
        },
      },
    ]);
    const send = (v: number, o: { gesture: string }) => m.run('set', { v }, o);
    const t = m.transactions.begin({ key: 'k', read: value, send });
    t.update(5);
    await flush();
    expect(m.transactions.pending.value).toBe(1);
    const undo = await m.run('undo');
    expect(undo.ok).toBe(true);
    expect(log).toEqual(['set 5 gesture', 'set 0 gesture', 'end tx discard', 'undo at 0']);
    expect(t.phase).toBe('cancelled');
    // a released one in the background is left to its work: Undo does not wait for it
    let land!: (r: { ok: boolean }) => void;
    const far = m.transactions.edit(
      { key: 'far', read: new State(false), background: true, send: () => new Promise((r) => (land = r)) },
      true,
    );
    await flush();
    expect((await m.run('undo')).ok).toBe(true);
    expect(m.transactions.has('far')).toBe(true);
    land({ ok: true });
    expect(await far).toEqual({ ok: true });
    m.retire();
  });
});
