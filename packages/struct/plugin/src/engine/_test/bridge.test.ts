/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import { Task } from '@molstar/core/task';
import type { PluginContext } from '@molstar/plugin/context';
import { CreateGroup } from '@molstar/plugin/state/transforms/misc/group';
import { EngineBridge, type EngineDataChange } from '../bridge.js';
import { composeEngineSpec, createEngine } from '../spec.js';
import { load1cbs, MinimalParts } from './fixture.js';

let engine: PluginContext;
beforeAll(async () => {
  engine = await createEngine(composeEngineSpec(MinimalParts).spec);
});
afterAll(() => engine.dispose());

/** The engine's streams the bridge follows, by their live observers (rxjs subjects). */
function observers(e: PluginContext) {
  const subjects = [
    e.state.data.behaviors.isUpdating,
    e.behaviors.state.isUpdating,
    e.state.data.events.cell.created,
    e.state.data.events.cell.stateUpdated,
    e.state.data.events.cell.removed,
    e.state.data.events.object.updated,
    e.state.data.events.object.created,
    e.events.log,
    e.events.task.progress,
    e.events.task.finished,
    e.managers.animation.events.updated,
    e.state.snapshotApplied,
  ];
  return subjects.reduce((n, s) => n + (s as unknown as { observers: unknown[] }).observers.length, 0);
}

describe('the engine bridge', () => {
  it('writes the data model once per engine state update', async () => {
    const bridge = new EngineBridge(engine);
    const writes: EngineDataChange[] = [];
    let updates = 0;
    const sub = engine.state.data.behaviors.isUpdating.subscribe((u) => {
      if (!u) updates++;
    });
    updates = 0; // the replayed value
    const unlisten = bridge.data.listen((c) => writes.push(c));

    const { cartoon } = await load1cbs(engine);
    expect(updates).toBeGreaterThan(1);
    expect(writes.length).toBe(updates);
    expect(writes.flatMap((w) => w.changed)).toContain(cartoon.ref);
    expect(writes.map((w) => w.revision)).toEqual(writes.map((_, i) => i + 1));

    // a transaction of several commits is one update, one write
    writes.length = 0;
    await engine.dataTransaction(async () => {
      for (let i = 0; i < 3; i++) {
        await engine
          .build()
          .toRoot()
          .apply(CreateGroup, { label: `g${i}` })
          .commit();
      }
    });
    expect(writes.length).toBe(1);
    expect(writes[0].changed.length).toBe(3);

    // a cell's state set outside an update is one write
    writes.length = 0;
    engine.state.data.updateCellState(cartoon.ref, { isHidden: true });
    expect(writes).toEqual([expect.objectContaining({ changed: [cartoon.ref] })]);

    // removal: one write naming the removed cells
    writes.length = 0;
    await engine.build().delete(cartoon.ref).commit();
    expect(writes.length).toBe(1);
    expect(writes[0].removed).toContain(cartoon.ref);

    unlisten();
    sub.unsubscribe();
    bridge.dispose();
  });

  it('holds no subscription after dispose', () => {
    const before = observers(engine);
    const bridge = new EngineBridge(engine);
    expect(bridge.liveSubscriptions).toBeGreaterThan(0);
    expect(observers(engine)).toBe(before + bridge.liveSubscriptions);
    let completed = 0;
    bridge.log.subscribe({ complete: () => completed++ });
    bridge.errors.subscribe({ complete: () => completed++ });
    bridge.canvas.subscribe({ complete: () => completed++ });
    bridge.transitions.subscribe({ complete: () => completed++ });
    bridge.snapshotApplied.subscribe({ complete: () => completed++ });
    bridge.representations.subscribe({ complete: () => completed++ });
    bridge.dispose();
    expect(bridge.liveSubscriptions).toBe(0);
    expect(observers(engine)).toBe(before);
    expect(completed).toBe(6);
  });

  it("follows the engine's tasks and log", async () => {
    const bridge = new EngineBridge(engine);
    const lines: string[] = [];
    bridge.log.subscribe((l) => lines.push(`${l.level}: ${l.message}`));
    engine.log.info('hello');
    expect(lines).toEqual(['info: hello']);

    let release!: () => void;
    const gate = new Promise<void>((r) => (release = r));
    const run = engine.runTask(
      Task.create('gated', async (ctx) => {
        await ctx.update({ message: 'waiting', isIndeterminate: true });
        await gate;
      }),
    );
    await vi.waitFor(() => expect(bridge.tasks.value.map((t) => t.label)).toEqual(['gated']), {
      timeout: 10_000,
      interval: 0,
    });
    release();
    await run;
    expect(bridge.tasks.value).toEqual([]);
    bridge.dispose();
  });
});
