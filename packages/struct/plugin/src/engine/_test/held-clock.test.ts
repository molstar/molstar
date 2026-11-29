/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { load1cbs, type SceneTestPlugin } from '../../models/_test/scene-fixture.js';
import { sessionTestPlugin } from '../../session/_test/fixture.js';
import { Trajectory } from '../../features/trajectory/index.js';
import type { LoadResult } from '../../load/types.js';
import { testStructPlugin } from '../../testing.js';
import { holdableClock, type ManualClock, manualClock, type StructClock } from '../ports.js';

// The held clock (plugin › Ports, The held clock): a run that renders frame by frame holds the clock port, so the
// port's own frames do nothing until it lets go and every frame's time is the stepper's.

describe('the held clock', () => {
  it("while held, the port's frames run nothing; the stepper runs those asked for at its time; release gives them back", async () => {
    const base = manualClock();
    const clock = holdableClock(base);
    const times: number[] = [];
    const tick = (t: number) => times.push(t);
    clock.requestFrame(tick);
    base.step(10);
    expect(times).toEqual([10]);
    clock.requestFrame(tick);
    const stepper = clock.hold();
    expect(clock.held).toBe(true);
    expect(stepper.time).toBe(clock.now());
    const start = stepper.time;
    // the port's own frame (asked before the hold) is dropped: its step runs nothing
    base.step(1000);
    clock.step?.call(clock, 1000);
    expect(times).toEqual([10]);
    await stepper.step(40);
    expect(times).toEqual([10, start + 40]);
    expect(clock.now()).toBe(start + 40);
    // asked while held: the next step's
    clock.requestFrame(tick);
    const cancelled = clock.requestFrame(tick);
    cancelled();
    await stepper.step(40);
    expect(times).toEqual([10, start + 40, start + 80]);
    // one holder at a time
    expect(() => clock.hold()).toThrow();
    // released: what was asked while held is asked of the port again
    clock.requestFrame(tick);
    stepper.release();
    stepper.release();
    expect(clock.held).toBe(false);
    await expect(stepper.step(1)).rejects.toThrow();
    base.step(5);
    expect(times).toHaveLength(4);
    expect(times[3]).toBe(1015);
  });

  it('held at a whole millisecond (the next): `t0 + 300 - t0` is 300 on a clock that started anywhere (EC-309)', () => {
    const now = 1795940716646.123;
    const clock = holdableClock({ now: () => now, requestFrame: () => () => {} } as StructClock);
    const stepper = clock.hold();
    expect(stepper.time).toBe(1795940716647);
    expect(stepper.time + 300 - stepper.time).toBe(300);
    stepper.release();
  });

  it('a step waits for the bound settle, and an aborted one rejects', async () => {
    const clock = holdableClock({ now: () => 0, requestFrame: () => () => {} } as StructClock);
    const seen: (AbortSignal | undefined)[] = [];
    const timeouts: (number | undefined)[] = [];
    clock.settle = async (signal, timeoutMs) => {
      seen.push(signal);
      timeouts.push(timeoutMs);
      if (signal?.aborted) throw new Error('aborted');
    };
    const stepper = clock.hold();
    await stepper.step(10);
    const abort = new AbortController();
    abort.abort();
    await expect(stepper.step(10, abort.signal)).rejects.toThrow('aborted');
    expect(seen).toEqual([undefined, abort.signal]);
    // a step's settle bounded by the holder's own timeout (a story's step), else the plugin's
    await stepper.step(10, undefined, { timeoutMs: 5000 });
    expect(timeouts).toEqual([undefined, undefined, 5000]);
    stepper.release();
  });
});

describe('the held clock in a plugin: frame-exact playback', () => {
  let p: SceneTestPlugin;
  let clock: ManualClock;
  beforeAll(async () => {
    p = await sessionTestPlugin();
    clock = p.plugin.host.clock as unknown as ManualClock;
    const one = await load1cbs(p.engine);
    await p.run('snapshot.add', { title: 'shown' });
    await p.run('scene.set-visibility', { node: one.cartoon, visible: false });
    await p.run('snapshot.add', { title: 'hidden' });
    await p.run('snapshot.set-duration', { key: 'shown', ms: 100 });
  });
  afterAll(() => p.dispose());

  it('a story steps only by the stepper: each step for its duration, the next shown and settled by the step', async () => {
    const stepper = p.plugin.host.clock.hold();
    try {
      await p.run('snapshot.play', { restart: true });
      expect(p.models.snapshots.current.value).toBe('shown');
      // the port's own frames: nothing moves
      clock.step(500);
      await p.settle();
      expect(p.models.snapshots.current.value).toBe('shown');
      // the first frame at the held time (a step of 0: where a video's first frame is), then 50 and 40 ms on
      await stepper.step(0);
      await stepper.step(50);
      await stepper.step(40);
      expect(p.models.snapshots.current.value).toBe('shown');
      // 100 ms after the first frame: the next step, shown when the step resolves
      await stepper.step(20);
      expect(p.models.snapshots.current.value).toBe('hidden');
    } finally {
      await p.run('snapshot.stop');
      stepper.release();
    }
    expect(p.plugin.host.clock.held).toBe(false);
  });
});

describe('the held clock in a plugin: a trajectory', () => {
  const Examples = new URL('../../../../../../data/examples/', import.meta.url);
  const file = (name: string) => ({
    name: name.split('/').pop()!,
    bytes: new Uint8Array(readFileSync(new URL(name, Examples))),
  });

  it('frames advance one per step of a frame time, each settled by the step; the port moves nothing', async () => {
    const base = manualClock();
    const q = await testStructPlugin({ features: [Trajectory], clock: base, fixtures: [] });
    try {
      const r = await q.api.data.loadTrajectory({
        model: { file: file('trajectory/protein.pdb') },
        coordinates: { file: file('trajectory/protein.dcd') },
      });
      if (!r.ok) throw new Error(r.message);
      const structure = (r.value as LoadResult).structures[0];
      await q.settle();
      const frames = q.models.frames.of(structure);
      const n = frames.value.frames;
      await q.commands.run('trajectory.set-options', { mode: 'once', secondsPerPass: n / 10 });
      const stepper = q.host.clock.hold();
      try {
        await q.commands.run('trajectory.play', { structure });
        base.step(10_000);
        await stepper.step(1);
        expect(frames.value.frame).toBe(0);
        // a frame each 100 ms: three steps of 100 ms, three frames, each written when its step resolves
        for (const f of [1, 2, 3]) {
          await stepper.step(100);
          expect(frames.value.frame).toBe(f);
        }
      } finally {
        await q.commands.run('trajectory.stop');
        stepper.release();
      }
    } finally {
      await q.dispose();
    }
  });
});
