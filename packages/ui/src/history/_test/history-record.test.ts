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
    expect(h.record('Set a to 5', person, before, { target: 'a' })).toBe(true);
    expect(h.steps.value).toMatchObject([{ label: 'Set a to 5', target: 'a', origin: person }]);
    expect((await h.undo()).ok).toBe(true);
    expect(s.get().a).toBe(0);
    expect((await h.redo()).ok).toBe(true);
    expect(s.get().a).toBe(5);
  });

  it('while a run is in flight it records nothing and is a change outside the history: undo never reverts the run, a failing run keeps the edit', async () => {
    const s = store({ a: 0, b: 0 });
    const h = new HistoryModel(s.port);
    let open!: () => void;
    const gate = new Promise<void>((r) => (open = r));
    const run = h.run('Set a', person, async () => {
      await gate;
      s.set('a', 1);
    });
    await tick();
    const before = s.port.checkpoint();
    s.set('b', 2);
    expect(h.record('Set b', person, before)).toBe(false);
    open();
    await run;
    // the run is the only step; the edit made meanwhile made the history unsafe, never a step after the run's
    expect(h.steps.value.map((x) => x.label)).toEqual(['Set a']);
    expect(h.steps.value[0].unsafe).toBeDefined();
    // a failing run restores its own checkpoint, which already holds the edit
    const failing = h.run(
      'Fail',
      person,
      async () => {
        s.set('a', 9);
        return 'bad';
      },
      { failed: (v) => v === 'bad' },
    );
    await failing;
    expect(s.get().b).toBe(2);
  });

  it('while an undo is restoring it records nothing', async () => {
    const s = store({ a: 0 });
    let open!: () => void;
    const gate = new Promise<void>((r) => (open = r));
    const port: HistoryPort<Record<string, number>> = {
      ...s.port,
      restore: async (c) => {
        await gate;
        return s.port.restore(c);
      },
    };
    const h = new HistoryModel(port);
    await h.run('Set a', person, async () => s.set('a', 1));
    const undo = h.undo();
    await tick();
    expect(h.record('Edit', person, s.port.checkpoint())).toBe(false);
    open();
    await undo;
    expect(h.steps.value.map((x) => x.label)).not.toContain('Edit');
  });

  it('with checkpoints off it records unsafe, as a run would', () => {
    const s = store({ a: 0 });
    const h = new HistoryModel(s.port);
    h.setCheckpointing(false);
    expect(h.record('Set a', person, s.port.checkpoint())).toBe(true);
    expect(h.steps.value[0]).toMatchObject({ unsafeCode: 'checkpoints-off' });
  });

  it('not recorded, it is a change outside the history: no step', () => {
    const s = store({ a: 0 });
    const h = new HistoryModel(s.port, { recording: false });
    expect(h.record('Set a', person, s.port.checkpoint())).toBe(false);
    expect(h.steps.value).toEqual([]);
  });
});
