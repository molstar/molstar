/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { keepLayout, type LayoutPort } from '../keep.js';
import { findView } from '../layout.js';
import { ShellModel, type ShellViewDef } from '../shell-model.js';
import { standardParts } from '../standard-parts.js';

// The keeper (shell §2, Persistence: the keeper): restores once, writes `save()` after the last layout write.

const def = (id: string, extra: Partial<ShellViewDef> = {}): ShellViewDef => ({
  id,
  title: id,
  icon: 'file',
  render: { mount: () => () => {} },
  ...extra,
});

const shellOf = () => {
  const s = new ShellModel({ parts: standardParts() });
  s.registerViews([def('a'), def('b'), def('c', { home: 'left' })]);
  return s;
};

const portOf = (stored?: unknown) => {
  const writes: unknown[] = [];
  const port: LayoutPort = { read: () => stored, write: (v) => void writes.push(v) };
  return { port, writes };
};

describe('keepLayout on the timers it is given', () => {
  it('waits on the timers it is given, never the global ones', () => {
    const queue: { fn: () => void; ms: number }[] = [];
    const timers = {
      setTimeout: (fn: () => void, ms: number) => queue.push({ fn, ms }) - 1,
      clearTimeout: (id: unknown) => {
        queue[id as number] = { fn: () => {}, ms: -1 };
      },
    };
    const spy = vi.spyOn(globalThis, 'setTimeout');
    const s = shellOf();
    const { port, writes } = portOf();
    const k = keepLayout(s, port, { debounceMs: 40, timers });
    s.toggleRail(false);
    s.close('a');
    expect(spy).not.toHaveBeenCalled();
    expect(k.pending).toBe(true);
    expect(queue.filter((q) => q.ms === 40)).toHaveLength(1);
    for (const q of queue) q.fn();
    expect(writes).toEqual([s.save()]);
    k.dispose();
  });
});

describe('keepLayout', () => {
  beforeEach(() => vi.useFakeTimers());
  afterEach(() => vi.useRealTimers());

  it('writes once after a burst of layout writes, debounceMs after the last', () => {
    const s = shellOf();
    const { port, writes } = portOf();
    const k = keepLayout(s, port, { debounceMs: 100 });
    s.toggleRail(false);
    vi.advanceTimersByTime(60);
    s.toggleRail(true);
    s.close('a');
    expect(k.pending).toBe(true);
    vi.advanceTimersByTime(99);
    expect(writes).toHaveLength(0);
    vi.advanceTimersByTime(1);
    expect(writes).toEqual([s.save()]);
    expect(k.pending).toBe(false);
    k.dispose();
  });

  it('writes nothing before a layout write, and uses 150 ms by default', () => {
    const s = shellOf();
    const { port, writes } = portOf();
    const k = keepLayout(s, port);
    vi.advanceTimersByTime(1000);
    expect(writes).toHaveLength(0);
    s.close('a');
    vi.advanceTimersByTime(149);
    expect(writes).toHaveLength(0);
    vi.advanceTimersByTime(1);
    expect(writes).toHaveLength(1);
    k.dispose();
  });

  it('flush writes what waits at once, and nothing when nothing waits', async () => {
    const s = shellOf();
    const { port, writes } = portOf();
    const k = keepLayout(s, port);
    await k.flush();
    expect(writes).toHaveLength(0);
    s.close('a');
    await k.flush();
    expect(writes).toHaveLength(1);
    expect(k.pending).toBe(false);
    vi.advanceTimersByTime(1000);
    expect(writes).toHaveLength(1);
    k.dispose();
  });

  it('dispose stops the write that waits and every later one', () => {
    const s = shellOf();
    const { port, writes } = portOf();
    const k = keepLayout(s, port);
    s.close('a');
    k.dispose();
    expect(k.pending).toBe(false);
    s.close('b');
    vi.advanceTimersByTime(1000);
    expect(writes).toHaveLength(0);
  });

  it('restores from the port once, without writing it back', () => {
    const first = shellOf();
    first.close('a');
    first.dock('b');
    const stored = JSON.parse(JSON.stringify(first.save()));
    const s = shellOf();
    const { port, writes } = portOf(stored);
    const k = keepLayout(s, port);
    expect(s.layout.value.hidden).toEqual(['a']);
    expect(findView(s.layout.value, 'b')).toBeDefined();
    vi.advanceTimersByTime(1000);
    expect(writes).toHaveLength(0);
    k.dispose();
  });

  it('keeps the default layout when the stored value is not a layout or the read throws', () => {
    const s = shellOf();
    const before = s.layout.value;
    const errors: unknown[] = [];
    const k = keepLayout(s, portOf({ version: 99, junk: true }).port);
    expect(s.layout.value).toBe(before);
    k.dispose();
    const k2 = keepLayout(
      s,
      {
        read: () => {
          throw new Error('bad');
        },
        write: () => {},
      },
      { onError: (e) => errors.push(e) },
    );
    expect(s.layout.value).toBe(before);
    expect(errors).toHaveLength(1);
    k2.dispose();
  });

  it('reports a rejected write and keeps following the layout', async () => {
    const s = shellOf();
    const errors: unknown[] = [];
    let n = 0;
    const k = keepLayout(
      s,
      {
        read: () => undefined,
        write: async () => {
          if (n++ === 0) throw new Error('disk');
        },
      },
      { onError: (e) => errors.push(e) },
    );
    s.close('a');
    await vi.advanceTimersByTimeAsync(150);
    expect(errors).toHaveLength(1);
    s.close('b');
    await vi.advanceTimersByTimeAsync(150);
    expect(n).toBe(2);
    k.dispose();
  });

  it('writes one at a time, the latest layout last, and flush waits for the one in flight', async () => {
    const s = shellOf();
    const done: string[] = [];
    const gates: (() => void)[] = [];
    let n = 0;
    const k = keepLayout(s, {
      read: () => undefined,
      write: async () => {
        const id = `w${n++}`;
        done.push(`start ${id}`);
        await new Promise<void>((r) => gates.push(r));
        done.push(`end ${id}`);
      },
    });
    s.close('a');
    await vi.advanceTimersByTimeAsync(150);
    s.close('b');
    await vi.advanceTimersByTimeAsync(150);
    expect(done).toEqual(['start w0']);
    let flushed = false;
    const f = k.flush().then(() => (flushed = true));
    await vi.advanceTimersByTimeAsync(0);
    expect(flushed).toBe(false);
    gates[0]();
    await vi.advanceTimersByTimeAsync(0);
    expect(done).toEqual(['start w0', 'end w0', 'start w1']);
    expect(flushed).toBe(false);
    gates[1]();
    await f;
    expect(done).toEqual(['start w0', 'end w0', 'start w1', 'end w1']);
    k.dispose();
  });
});
