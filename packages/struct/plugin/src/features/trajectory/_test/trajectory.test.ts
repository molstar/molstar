/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import type { PluginContext } from '@molstar/plugin/context';
import { PluginStateObject as SO } from '@molstar/plugin/state/objects';
import { afterEach, describe, expect, it } from 'vitest';
import type { LoadResult } from '../../../load/types.js';
import type { StructPlugin } from '../../../plugin.js';
import { type ManualClock, manualClock, testStructPlugin } from '../../../testing.js';
import { nextFrame, Trajectory } from '../index.js';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { TrajectoryAnimationParams } from '@molstar/plugin/state/animation/trajectory';

/** A case of v5's `duration` (its params). */
const durationCase = (name: string) =>
  ((TrajectoryAnimationParams.duration as PD.Mapped<any>).map(name) as PD.Group<PD.Params>).params;

const Examples = new URL('../../../../../../../data/examples/', import.meta.url);
const file = (name: string) => ({
  name: name.split('/').pop()!,
  bytes: new Uint8Array(readFileSync(new URL(name, Examples))),
});

let p: StructPlugin | undefined;
let clock: ManualClock;
afterEach(async () => {
  await p?.dispose();
  p = undefined;
});

async function make() {
  clock = manualClock();
  p = await testStructPlugin({ features: [Trajectory], clock, fixtures: [] });
  return p;
}

async function value<T>(r: Promise<{ ok: boolean; value?: unknown; message?: string; detail?: unknown }>) {
  const out = await r;
  if (!out.ok) throw Object.assign(new Error(out.message), { detail: out.detail });
  return out.value as T;
}

/** A model and its coordinates, one step. */
async function loadProtein(q: StructPlugin) {
  return value<LoadResult>(
    q.api.data.loadTrajectory({
      model: { file: file('trajectory/protein.pdb') },
      coordinates: { file: file('trajectory/protein.dcd') },
    }),
  );
}

describe('data.load-trajectory', () => {
  it('a model and its coordinates (files or URLs) are one structure with frames, one step', async () => {
    const q = await make();
    const r = await loadProtein(q);
    await q.settle();
    expect(r.structures).toHaveLength(1);
    expect(q.models.history.steps.value).toHaveLength(1);
    const got = await value<{ frames: number; frame: number }>(q.api.trajectory.get({ structure: r.structures[0] }));
    expect(got.frame).toBe(0);
    expect(got.frames).toBeGreaterThan(1);
    // from a URL, read through the read policy as the run's: a URL that is not there fails the load, nothing made
    const missing = await q.api.data.loadTrajectory({
      model: { url: 'fixture:protein.pdb' },
      coordinates: { file: file('trajectory/protein.dcd') },
    });
    expect(missing).toMatchObject({ ok: false, detail: { code: 'struct.data.load-failed' } });
    expect(q.models.history.steps.value).toHaveLength(1);
  });

  it('data.add-trajectory (v5’s AddTrajectory): a model and coordinates the tree has become a structure with frames and v5’s properties nodes, one step', async () => {
    const q = await make();
    await loadProtein(q);
    await q.settle();
    const engine = (q as unknown as { host: { engine: PluginContext } }).host.engine;
    const cells = [...engine.state.data.cells.values()];
    const model = cells.find((c) => SO.Molecule.Model.is(c.obj))!.transform.ref;
    const coordinates = cells.find((c) => SO.Molecule.Coordinates.is(c.obj))!.transform.ref;
    const steps = q.models.history.steps.value.length;
    const r = await value<LoadResult>(q.api.data.addTrajectory({ model, coordinates, label: 'Again' }));
    await q.settle();
    expect(r.structures).toHaveLength(1);
    expect(q.models.history.steps.value).toHaveLength(steps + 1);
    const got = await value<{ frames: number }>(q.api.trajectory.get({ structure: r.structures[0] }));
    expect(got.frames).toBeGreaterThan(1);
    // the new structure's hierarchy has v5's properties nodes, as every load makes them
    const names = new Set([...engine.state.data.cells.values()].map((c) => c.transform.transformer.definition.name));
    expect(names).toContain('custom-model-properties');
    expect(names).toContain('custom-structure-properties');
    const own = [...engine.state.data.cells.values()].filter((c) => c.transform.parent === r.structures[0]);
    expect(own.map((c) => c.transform.transformer.definition.name)).toContain('custom-structure-properties');
    // a ref that is not a model of the tree is refused by the form's own choice
    const bad = await q.api.data.addTrajectory({ model: coordinates, coordinates });
    expect(bad.ok).toBe(false);
  });

  it('a topology and its coordinates (Amber), and parts that are not what they say fail, nothing made', async () => {
    const q = await make();
    const r = await loadProtein(q);
    const steps = q.models.history.steps.value.length;
    const amber = await value<LoadResult>(
      q.api.data.loadTrajectory({
        model: { file: file('trajectory/protein.parm7') },
        coordinates: { file: file('trajectory/protein.nc') },
      }),
    );
    expect(amber.structures).toHaveLength(1);
    const swapped = await q.api.data.loadTrajectory({
      model: { file: file('trajectory/protein.dcd') },
      coordinates: { file: file('trajectory/protein.dcd') },
    });
    expect(swapped).toMatchObject({ ok: false, detail: { code: 'struct.data.not-a-model' } });
    const notCoordinates = await q.api.data.loadTrajectory({
      model: { file: file('trajectory/protein.pdb') },
      coordinates: { file: file('trajectory/protein.pdb') },
    });
    expect(notCoordinates).toMatchObject({ ok: false, detail: { code: 'struct.data.not-coordinates' } });
    await q.settle();
    expect(q.models.history.steps.value).toHaveLength(steps + 1);
    expect(q.models.scene.resolveStructures().refs).toEqual([r.structures[0], amber.structures[0]]);
  });
});

describe('frames and playback', () => {
  it('`set-frame` shows a frame (viewing: no step), past the frames fails; the latest asked wins (EC-111)', async () => {
    const q = await make();
    const [s] = (await loadProtein(q)).structures;
    const steps = q.models.history.steps.value.length;
    const [a, b] = await Promise.all([
      q.api.trajectory.setFrame({ structure: s, frame: 2 }),
      q.api.trajectory.setFrame({ structure: s, frame: 3 }),
    ]);
    expect(a.ok && b.ok).toBe(true);
    await q.settle();
    expect((await value<{ frame: number }>(q.api.trajectory.get({ structure: s }))).frame).toBe(3);
    expect(q.models.history.steps.value).toHaveLength(steps);
    const past = await q.api.trajectory.setFrame({ structure: s, frame: 10_000 });
    expect(past).toMatchObject({ ok: false, detail: { code: 'struct.trajectory.no-frame' } });
  });

  it("models.frames: a structure's frame follows a frame set and a playback's tick; one frame without any", async () => {
    const q = await make();
    const [s] = (await loadProtein(q)).structures;
    const frame = q.models.frames.of(s);
    const { frames } = await value<{ frames: number }>(q.api.trajectory.get({ structure: s }));
    expect(frame.value).toMatchObject({ frame: 0, frames, periodic: 'whole' });
    await value(q.api.trajectory.setFrame({ structure: s, frame: 3 }));
    await q.settle();
    expect(frame.value.frame).toBe(3);
    await value(q.api.trajectory.setOptions({ secondsPerPass: frames / 10 }));
    await value(q.api.trajectory.play({ structure: s }));
    for (let i = 0; i < 3; i++) {
      clock.step(100);
      await q.settle({ frames: false });
    }
    await value(q.api.trajectory.stop());
    expect(frame.value.frame).toBe((await value<{ frame: number }>(q.api.trajectory.get({ structure: s }))).frame);
    expect(frame.value.frame).not.toBe(3);
    expect(q.models.frames.of('nothing').value).toEqual({ frame: 0, frames: 1 });
    // a structure gone: one frame, and let go
    const model = q.models.frames as unknown as { size: number };
    expect(model.size).toBe(1);
    await value(q.commands.run('session.clear', { confirm: true }));
    await q.settle();
    expect(frame.value).toEqual({ frame: 0, frames: 1 });
    expect(model.size).toBe(0);
  });

  it('plays on the clock port, a frame per share of a pass; stop ends it; options change how', async () => {
    const q = await make();
    const [s] = (await loadProtein(q)).structures;
    const { frames } = await value<{ frames: number }>(q.api.trajectory.get({ structure: s }));
    await value(q.api.trajectory.setOptions({ secondsPerPass: frames / 10 }));
    await value(q.api.trajectory.play({ structure: s }));
    expect(q.models.trajectory.value.playing).toBe(s);
    for (let i = 0; i < 3; i++) {
      clock.step(100);
      await q.settle({ frames: false });
    }
    const now = await value<{ frame: number; playing: boolean }>(q.api.trajectory.get({ structure: s }));
    expect(now.playing).toBe(true);
    expect(now.frame).toBeGreaterThan(0);
    await value(q.api.trajectory.stop());
    expect(q.models.trajectory.value.playing).toBeUndefined();
    const stopped = (await value<{ frame: number }>(q.api.trajectory.get({ structure: s }))).frame;
    clock.step(1000);
    await q.settle({ frames: false });
    expect((await value<{ frame: number }>(q.api.trajectory.get({ structure: s }))).frame).toBe(stopped);
  });

  it('a tick while a lane run is open writes nothing: no frame joins that run’s step', async () => {
    const q = await make();
    const [s] = (await loadProtein(q)).structures;
    const { frames } = await value<{ frames: number }>(q.api.trajectory.get({ structure: s }));
    await value(q.api.trajectory.setOptions({ secondsPerPass: frames / 10 }));
    await value(q.api.trajectory.play({ structure: s }));
    clock.step(100);
    await q.settle({ frames: false });
    const before = (await value<{ frame: number }>(q.api.trajectory.get({ structure: s }))).frame;
    await q.commands.group('An edit', async () => {
      for (let i = 0; i < 3; i++) clock.step(100);
      const inside = await value<{ frame: number }>(q.api.trajectory.get({ structure: s }));
      expect(inside.frame).toBe(before);
    });
    clock.step(100);
    await q.settle({ frames: false });
    expect((await value<{ frame: number }>(q.api.trajectory.get({ structure: s }))).frame).not.toBe(before);
  });

  it('EC-110: a structure with one frame has nothing to play', async () => {
    const q = await make();
    const one = await value<LoadResult>(q.api.data.loadFiles({ files: [file('1crn.cif')] }));
    const r = await q.api.trajectory.play({ structure: one.structures[0] });
    expect(r).toMatchObject({ ok: false, detail: { code: 'struct.trajectory.no-frames' } });
  });

  it('loop wraps, palindrome turns back, once ends', () => {
    expect(nextFrame(4, 5, 'loop', 1)).toEqual([0, 1]);
    expect(nextFrame(4, 5, 'palindrome', 1)).toEqual([3, -1]);
    expect(nextFrame(0, 5, 'palindrome', -1)).toEqual([1, 1]);
    expect(nextFrame(4, 5, 'once', 1)).toBeUndefined();
  });
});

describe("v5's playback options: direction and timing (trajectory.set-options)", () => {
  const frameOf = async (q: StructPlugin, s: string) =>
    (await value<{ frame: number }>(q.api.trajectory.get({ structure: s }))).frame;
  const step = async (q: StructPlugin, ms: number) => {
    clock.step(ms);
    await q.settle({ frames: false });
  };

  it("the defaults are v5's trajectory animation's: loop forward, a fixed 5 s pass, 30 fps computed and sequential", async () => {
    const q = await make();
    const v5 = PD.getDefaultValues(TrajectoryAnimationParams);
    const t = q.models.trajectory.value;
    expect(t).toMatchObject({ mode: v5.mode.name, direction: 'forward', timing: v5.duration.name });
    expect(t.secondsPerPass).toBe((PD.getDefaultValues(durationCase('fixed')) as { durationInS: number }).durationInS);
    expect(t.targetFps).toBe((PD.getDefaultValues(durationCase('computed')) as { targetFps: number }).targetFps);
    expect(t.maxFps).toBe((PD.getDefaultValues(durationCase('sequential')) as { maxFps: number }).maxFps);
    expect((v5.mode.params as { direction: string }).direction).toBe('forward');
  });

  it('backward: a loop runs from the last frame down and wraps; a single pass from frame 0 runs from the last down', async () => {
    const q = await make();
    const [s] = (await loadProtein(q)).structures;
    const { frames } = await value<{ frames: number }>(q.api.trajectory.get({ structure: s }));
    await value(q.api.trajectory.setOptions({ direction: 'backward', secondsPerPass: frames / 10 }));
    await value(q.api.trajectory.play({ structure: s }));
    await step(q, 100);
    await step(q, 100);
    expect(await frameOf(q, s)).toBe(frames - 1);
    await step(q, 100);
    expect(await frameOf(q, s)).toBe(frames - 2);
    await value(q.api.trajectory.stop());
    // where a load leaves it: frame 0
    await value(q.api.trajectory.setFrame({ structure: s, frame: 0 }));
    await value(q.api.trajectory.setOptions({ mode: 'once' }));
    await value(q.api.trajectory.play({ structure: s }));
    await step(q, 0);
    await step(q, 100);
    expect(await frameOf(q, s)).toBe(frames - 1);
    expect(q.models.trajectory.value.playing).toBe(s);
    await step(q, 100);
    expect(await frameOf(q, s)).toBe(frames - 2);
    for (let i = 0; i < frames; i++) await step(q, 100);
    expect(await frameOf(q, s)).toBe(0);
    expect(q.models.trajectory.value.playing).toBeUndefined();
  });

  it('computed: a frame each 1/targetFps whatever the pass, the frames a late tick missed skipped', async () => {
    const q = await make();
    const [s] = (await loadProtein(q)).structures;
    await value(q.api.trajectory.setOptions({ timing: 'computed', targetFps: 10, secondsPerPass: 120 }));
    await value(q.api.trajectory.play({ structure: s }));
    await step(q, 0);
    await step(q, 100);
    expect(await frameOf(q, s)).toBe(1);
    await step(q, 300);
    expect(await frameOf(q, s)).toBe(4);
  });

  it('sequential: every frame shown, at most maxFps', async () => {
    const q = await make();
    const [s] = (await loadProtein(q)).structures;
    await value(q.api.trajectory.setOptions({ timing: 'sequential', maxFps: 10 }));
    await value(q.api.trajectory.play({ structure: s }));
    await step(q, 0);
    await step(q, 50);
    expect(await frameOf(q, s)).toBe(0);
    await step(q, 50);
    expect(await frameOf(q, s)).toBe(1);
    await step(q, 300);
    expect(await frameOf(q, s)).toBe(2);
  });

  it("the options are the command's params, each where v5 shows it; a change is one result, the same nothing", async () => {
    const q = await make();
    await loadProtein(q);
    const params = q.commands.get('trajectory.set-options')!.params!() as Record<string, PD.Any>;
    expect(Object.keys(params)).toEqual(['mode', 'direction', 'timing', 'secondsPerPass', 'targetFps', 'maxFps']);
    const shown = (values: object) =>
      Object.entries(params)
        .filter(([, p]) => !p.hideIf?.(values))
        .map(([k]) => k);
    expect(shown({ mode: 'palindrome', timing: 'computed' })).toEqual(['mode', 'timing', 'targetFps']);
    expect(shown({ mode: 'loop', timing: 'sequential' })).toEqual(['mode', 'direction', 'timing', 'maxFps']);
    // a pass's seconds as v5's: 1 to 120
    expect(params.secondsPerPass).toMatchObject({ min: 1, max: 120 });
    expect((await q.api.trajectory.setOptions({ secondsPerPass: 600 })).ok).toBe(false);
    expect((await q.api.trajectory.setOptions({ maxFps: 30 })).message).toBe('The playback is set so already');
    expect((await q.api.trajectory.setOptions({ maxFps: 20 })).message).toBe('Playback options set');
  });
});

describe('models as frames, periodic boxes', () => {
  it('F-TRAJ-5: a many-model file as frames of one structure, or each its own structure', async () => {
    const q = await make();
    const peptide = file('trajectory/periodic/split-peptide.gro');
    const frames = await value<LoadResult>(q.api.data.loadFiles({ files: [peptide] }));
    expect(frames.structures).toHaveLength(1);
    const n = (await value<{ frames: number }>(q.api.trajectory.get({ structure: frames.structures[0] }))).frames;
    expect(n).toBe(8);
    const each = await value<LoadResult>(q.api.data.loadFiles({ files: [peptide], models: 'structures' }));
    expect(each.structures).toHaveLength(8);
  });

  it('F-TRAJ-4: a frame in a box made whole, in the box, or as in the file; a structure with no box fails', async () => {
    const q = await make();
    const [s] = (
      await value<LoadResult>(q.api.data.loadFiles({ files: [file('trajectory/periodic/split-peptide.gro')] }))
    ).structures;
    const steps = q.models.history.steps.value.length;
    const off = await value(q.api.trajectory.setPeriodic({ structure: s, on: false }));
    expect(off).toBeUndefined();
    expect(q.models.history.steps.value).toHaveLength(steps + 1);
    const same = await q.api.trajectory.setPeriodic({ structure: s, on: false });
    expect(same).toMatchObject({ ok: true, result: { changed: false } });
    await value(q.api.trajectory.setPeriodic({ structure: s, on: true, periodic: 'box' }));
    const crn = await value<LoadResult>(q.api.data.loadFiles({ files: [file('1crn.cif')] }));
    const none = await q.api.trajectory.setPeriodic({ structure: crn.structures[0], on: true });
    expect(none).toMatchObject({ ok: false, detail: { code: 'struct.trajectory.no-box' } });
  });
});
