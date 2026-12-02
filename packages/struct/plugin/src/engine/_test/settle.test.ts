/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { OrderedSet } from '@molstar/core/data/int';
import { StateSelection } from '@molstar/core/state';
import { Task } from '@molstar/core/task';
import { SingleAsyncQueue } from '@molstar/core/util/single-async-queue';
import { StructureElement } from '@molstar/model/model/structure';
import type { Structure } from '@molstar/model/model/structure';
import {
  StructureFocusRepresentation,
  StructureFocusRepresentationTags,
} from '@molstar/plugin/behavior/dynamic/selection/structure-focus-representation';
import { VolumeStreaming } from '@molstar/plugin/behavior/dynamic/volume-streaming/behavior';
import { PluginCommands } from '@molstar/plugin/commands';
import { PluginSpec } from '@molstar/plugin/spec';
import { CreateGroup } from '@molstar/plugin/state/transforms/misc/group';
import type { EngineLoop } from '../loop.js';
import type { StructClock } from '../ports.js';
import { createEngineHost, type EngineHost } from '../host.js';
import { collectPending, engineSettleSources, type PendingWork, type SettleSource, settleSources } from '../settle.js';
import { load1cbs, MinimalParts } from './fixture.js';

let host: EngineHost;
let structureRef: string;
beforeAll(async () => {
  host = await createEngineHost({
    parts: [
      ...MinimalParts,
      {
        id: 'focus',
        engine: {
          behaviors: [PluginSpec.Behavior(StructureFocusRepresentation, { components: ['target', 'surroundings'] })],
        },
      },
    ],
  });
  structureRef = (await load1cbs(host.engine)).structure.ref;
  await host.settle();
});
afterAll(() => host.dispose());

const kinds = (pending: readonly PendingWork[]) => pending.map((p) => p.kind);
const pendingNow = () => host.settle({ timeoutMs: 0, onTimeout: 'resolve', frames: true });

/** A task held open until released. */
function gatedTask(label: string) {
  let release!: () => void;
  const gate = new Promise<void>((r) => (release = r));
  const task = Task.create(label, async () => {
    await gate;
  });
  return { task, release };
}

describe('settle: a counter per source', () => {
  it("the engine's state updates (isUpdating)", async () => {
    let during: PendingWork[] = [];
    const sub = host.engine.state.data.behaviors.isUpdating.subscribe((u) => {
      if (u) during = collectPending(engineSources(), false);
    });
    const group = host.engine.build().toRoot().apply(CreateGroup, { label: 'g' });
    const update = group.commit();
    // before the update starts (it is queued), its task covers the gap
    expect((await pendingNow()).pending).toContainEqual({ kind: 'task', label: 'Update Tree' });
    sub.unsubscribe();
    expect(during).toContainEqual({ kind: 'engine-update', label: 'engine state update' });
    let done = false;
    update.then(() => (done = true));
    const result = await host.settle();
    expect(result).toEqual({ settled: true, pending: [] });
    // settled means the update's work is done, not only that the update returned
    expect(done).toBe(true);
    expect(host.engine.state.data.cells.get(group.ref)?.status).toBe('ok');
  });

  it("the engine's task manager: a public count of tasks running", async () => {
    const { task, release } = gatedTask('gated task');
    const run = host.engine.runTask(task);
    expect(host.engine.managers.task.runningCount).toBe(1);
    expect((await pendingNow()).pending).toContainEqual({ kind: 'task', label: 'gated task' });
    const settled = host.settle();
    release();
    expect(await settled).toEqual({ settled: true, pending: [] });
    await run;
    expect(host.engine.managers.task.runningCount).toBe(0);
  });

  it("the engine's commands: in flight between dispatch and its resolve", async () => {
    const state = host.engine.state.data;
    const p = PluginCommands.State.Update(host.engine, {
      state,
      tree: state.build().toRoot().apply(CreateGroup, { label: 'by command' }),
    });
    // counted in the same tick as the dispatch: the action runs after an await
    expect(host.engine.commands.inFlight).toBe(1);
    // named by its place in PluginCommands
    expect(collectPending(engineSources(), false)).toContainEqual({ kind: 'command', label: 'engine State.Update' });
    await host.settle();
    expect(host.engine.commands.inFlight).toBe(0);
    await p;
  });

  it('the focus representation: its pending update, set before it commits', async () => {
    const structure = host.engine.state.data.cells.get(structureRef)!.obj!.data as Structure;
    const unit = structure.units[0];
    host.engine.managers.structure.focus.setFromLoci(
      StructureElement.Loci(structure, [{ unit, indices: OrderedSet.ofSingleton(50 as StructureElement.UnitIndex) }]),
    );
    const built = () =>
      host.engine.state.data.select(
        StateSelection.Generators.root.subtree().withTag(StructureFocusRepresentationTags.SurrRepr),
      ).length;
    // the spike's finding: idle and not built right after setFromLoci
    expect(host.engine.state.data.behaviors.isUpdating.value).toBe(false);
    expect(built()).toBe(0);
    expect(kinds(collectPending(engineSources(), false))).toContain('focus');
    await host.settle();
    expect(built()).toBe(1);
  });

  it('volume streaming: its pending reads and updates until the last one queued ran', async () => {
    // the behavior's queue alone: a streaming entry needs a server (never reached in tests)
    const behavior = Object.assign(Object.create(VolumeStreaming.Behavior.prototype), {
      plugin: host.engine,
      updateQueue: new SingleAsyncQueue(),
      lastJob: 0,
      streamingDone: undefined,
    }) as { enqueue(job: () => Promise<void>): void };
    const gates = [gatedTask('a'), gatedTask('b'), gatedTask('c')];
    const ran: string[] = [];
    const job = (i: number) => async () => {
      ran.push('abc'[i]);
      await gates[i].task.run();
    };
    behavior.enqueue(job(0));
    behavior.enqueue(job(1)); // replaced by the next before it runs
    behavior.enqueue(job(2));
    expect(collectPending(engineSources(), false)).toEqual([{ kind: 'streaming', label: 'volume streaming' }]);
    gates[0].release();
    await new Promise((r) => setTimeout(r, 0));
    expect(kinds(collectPending(engineSources(), false))).toEqual(['streaming']);
    const settled = host.settle();
    gates[2].release();
    expect(await settled).toEqual({ settled: true, pending: [] });
    expect(ran).toEqual(['a', 'c']);
  });

  it('scheduled immediates and timers: queued and not yet run', async () => {
    let ran = 0;
    host.engine.pendingWork.schedule('an immediate', () => ran++);
    const cancel = host.engine.pendingWork.schedule('a timer', () => ran++, 10_000);
    expect((await pendingNow()).pending).toEqual([
      { kind: 'scheduled', label: 'an immediate' },
      { kind: 'scheduled', label: 'a timer' },
    ]);
    cancel();
    await host.settle();
    expect(ran).toBe(1);
  });

  it("the bridge's writes: collected during an update, pending until it ends", async () => {
    let seen: PendingWork[] = [];
    const off = host.engine.state.data.events.cell.created.subscribe(() => {
      seen = collectPending(engineSources(), false);
    });
    await host.engine.build().toRoot().apply(CreateGroup, { label: 'bridged' }).commit();
    off.unsubscribe();
    expect(kinds(seen)).toContain('bridge');
    expect(host.bridge.pendingWrites).toBe(0);
  });

  it('a frame: asked for and not yet drawn, driven on the manual clock with frames only', async () => {
    // a canvas stand-in: work for two ticks, then idle (a real one: the attach tests, native GL)
    let ticks = 0;
    const canvas3d = {
      get isIdle() {
        return ticks >= 2;
      },
      tick: () => ticks++,
    };
    (host.engine as { canvas3d: unknown }).canvas3d = canvas3d;
    try {
      expect(await host.settle({ frames: false })).toEqual({ settled: true, pending: [] });
      expect(ticks).toBe(0);
      expect(kinds((await pendingNow()).pending)).toEqual(['frame']);
      expect(await host.settle({ frames: true })).toEqual({ settled: true, pending: [] });
      expect(ticks).toBe(2);
    } finally {
      (host.engine as { canvas3d: unknown }).canvas3d = undefined;
    }
  });
});

describe('settle: options', () => {
  it('names what is pending at its timeout', async () => {
    const { task, release } = gatedTask('loading 1cbs');
    const run = host.engine.runTask(task);
    const error = await host.settle({ timeoutMs: 20 }).catch((e) => e);
    expect(error.code).toBe('struct.plugin.settle-timeout');
    expect(error.message).toMatch(/task: loading 1cbs/);
    expect(error.pending).toEqual([{ kind: 'task', label: 'loading 1cbs' }]);
    expect(await host.settle({ timeoutMs: 20, onTimeout: 'resolve' })).toEqual({
      settled: false,
      pending: [{ kind: 'task', label: 'loading 1cbs' }],
    });
    release();
    await run;
  });

  it('rejects with aborted when the signal aborted though nothing is pending', async () => {
    const controller = new AbortController();
    const settled = host.settle({ signal: controller.signal }).catch((e) => e);
    controller.abort();
    expect(await settled).toMatchObject({ code: 'aborted' });
  });

  it("rejects with aborted on the caller's signal", async () => {
    const { task, release } = gatedTask('held');
    const run = host.engine.runTask(task);
    const controller = new AbortController();
    const settled = host.settle({ signal: controller.signal }).catch((e) => e);
    controller.abort('the test is done');
    expect(await settled).toMatchObject({ code: 'aborted', name: 'AbortError' });
    release();
    await run;
  });

  it("waits on the plugin's own sources with the engine's", async () => {
    let busy = true;
    const extra: SettleSource = {
      collect: (out) => {
        if (busy) out.push({ kind: 'lazy', label: 'the sequence feature' });
      },
    };
    expect((await host.settle({ timeoutMs: 0, onTimeout: 'resolve' }, [extra])).pending).toEqual([
      { kind: 'lazy', label: 'the sequence feature' },
    ]);
    setTimeout(() => (busy = false), 5);
    expect(await settleSources([extra])).toEqual({ settled: true, pending: [] });
  });
});

describe('settle: a clock that draws no frames', () => {
  // a page whose frames never come (hidden): the clock is paused and never ticks (plugin › Settle)
  const stalled = (paused: boolean): StructClock => ({ now: () => 0, requestFrame: () => () => {}, paused });
  const busyLoop = { hasWork: true, requestFrame() {} } as unknown as EngineLoop;

  it('settles without waiting for the frame and reports the paused clock once', async () => {
    let told = 0;
    const sources = engineSettleSources(host.engine, host.bridge, busyLoop, stalled(true), undefined, () => told++);
    expect(collectPending(sources, true).filter((p) => p.kind === 'frame')).toEqual([]);
    for (let i = 0; i < 3; i++)
      expect(await settleSources(sources, { timeoutMs: 1000 })).toEqual({ settled: true, pending: [] });
    expect(told).toBe(1);
  });

  it('a running clock still waits for its frame, and tells again after a pause ends', () => {
    let told = 0;
    const clock = { ...stalled(true) } as { paused: boolean } & StructClock;
    const sources = engineSettleSources(host.engine, host.bridge, busyLoop, clock, undefined, () => told++);
    collectPending(sources, true);
    clock.paused = false;
    expect(collectPending(sources, true)).toContainEqual({ kind: 'frame', label: 'a frame asked for' });
    clock.paused = true;
    collectPending(sources, true);
    expect(told).toBe(2);
  });
});

/** The engine's sources as the host reads them. */
function engineSources() {
  return engineSettleSources(host.engine, host.bridge, host.loop, host.clock);
}
