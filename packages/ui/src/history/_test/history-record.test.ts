/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { HistoryModel, type HistoryPort } from '../history-model.js';

// A step for a change already made (history §1, Record): the caller's checkpoint, queued with the runs.

function store(initial: Record<string, number> = {}) {
  let state = { ...initial };
  const port: HistoryPort<Record<string, number>> = {
    checkpoint: () => ({ ...state }),
    restore: async (c) => {
      state = { ...c };
    },
  };
  return {
    port,
    get: () => state,
    set: (k: string, v: number) => {
      state = { ...state, [k]: v };
    },
  };
}

const person = { kind: 'person' };
const tick = () => new Promise((r) => setTimeout(r, 0));

describe('HistoryModel.record', () => {
  it('records a step with the caller’s checkpoint; undo restores it through the port, redo goes back', async () => {
    const s = store({ a: 0 });
    const h = new HistoryModel(s.port);
    const before = s.port.checkpoint();
    s.set('a', 5);
    const step = await h.record('Set a to 5', person, before, { target: 'a' });
    expect(step).toMatchObject({ label: 'Set a to 5', target: 'a', origin: person });
    expect(h.steps.value.map((x) => x.label)).toEqual(['Set a to 5']);
    expect((await h.undo()).ok).toBe(true);
    expect(s.get().a).toBe(0);
    expect((await h.redo()).ok).toBe(true);
    expect(s.get().a).toBe(5);
  });

  it('is queued in order with runs: never between a run’s checkpoint and its work', async () => {
    const s = store({ a: 0, b: 0 });
    const h = new HistoryModel(s.port);
    let open!: () => void;
    const gate = new Promise<void>((r) => (open = r));
    const run = h.run('Set a', person, async () => {
      await gate;
      s.set('a', 1);
    });
    await tick();
    expect(h.running.value).toBe(1);
    // an edit made at once while the run is in flight, its checkpoint the state then
    const before = s.port.checkpoint();
    s.set('b', 2);
    const recorded = h.record('Set b', person, before);
    await tick();
    // not yet: the run holds the lock
    expect(h.steps.value).toEqual([]);
    open();
    await run;
    await recorded;
    expect(h.steps.value.map((x) => x.label)).toEqual(['Set b', 'Set a']);
    expect(h.running.value).toBe(0);
  });

  it('not recorded, it is a change outside the history: no step', async () => {
    const s = store({ a: 0 });
    const h = new HistoryModel(s.port, { recording: false });
    const before = s.port.checkpoint();
    s.set('a', 1);
    expect(await h.record('Set a', person, before)).toBeUndefined();
    expect(h.steps.value).toEqual([]);
  });

  it('a clear since the call records nothing', async () => {
    const s = store({ a: 0 });
    const h = new HistoryModel(s.port);
    const before = s.port.checkpoint();
    s.set('a', 1);
    const recorded = h.record('Set a', person, before);
    h.clear();
    expect(await recorded).toBeUndefined();
    expect(h.steps.value).toEqual([]);
  });
});
