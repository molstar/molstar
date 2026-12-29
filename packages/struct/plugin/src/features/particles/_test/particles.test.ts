/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { readFileSync } from 'node:fs';
import { afterAll, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import type { LoadResult } from '../../../load/types.js';
import type { StructPluginInternals } from '../../../plugin.js';
import { type ManualClock, manualClock, testStructPlugin } from '../../../testing.js';
import { Trajectory } from '../../trajectory/index.js';
import { Particles } from '../index.js';
import { StateTransformer } from '@molstar/core/state';
import { ParticleActions } from '@molstar/engine/particles-registry';
import { ParticlesRepresentation3D } from '@molstar/engine/state/transforms/particles/representation';
import { ParticleTransformers } from '../engine.js';
import { ParticleTileSetFromList, ParticleTilesView } from '@molstar/engine/state/transforms/particles/tiles';

// Particle lists on the two smallest fixtures (5 spheres over 5 frames; 300 picks), one plugin for the file, reset by
// `session.clear` (plugin › Testing). Run on its own (the particle suites' memory rule): by path, one worker.

const Examples = new URL('../../../../../../../data/examples/particles/', import.meta.url);
const file = (name: string) => ({ name, bytes: new Uint8Array(readFileSync(new URL(name, Examples))) });

let p: StructPluginInternals;
let clock: ManualClock;
beforeAll(async () => {
  clock = manualClock();
  p = (await testStructPlugin({ features: [Trajectory, Particles], clock })) as StructPluginInternals;
});
afterAll(() => p.dispose());
beforeEach(async () => {
  await p.commands.run('session.clear', { confirm: true });
  await p.settle();
});

async function value<T>(r: Promise<{ ok: boolean; value?: unknown; message?: string; detail?: unknown }>) {
  const out = await r;
  if (!out.ok) throw Object.assign(new Error(out.message), { detail: out.detail });
  return out.value as T;
}

const steps = () => p.models.history.steps.value.length;
const cells = () => p.host.engine.state.data.cells;
const listIn = (r: LoadResult) => r.made.find((m) => m.kind === 'particles')!.ref;
const row = (ref: string) => p.models.particles.value.find((l) => l.ref === ref)!;
const loadSim = () => value<LoadResult>(p.api.data.loadFiles({ files: [file('small.simularium')] }));
const loadStar = (params?: object) =>
  value<LoadResult>(p.api.data.loadFiles({ files: [file('relion-subtomo.star')], ...(params ? { params } : {}) }));

describe('the kinds of particle cells', () => {
  it('are the transforms alone, not the actions a cell is not made with', () => {
    expect(ParticleTransformers).toContain(ParticlesRepresentation3D);
    expect(ParticleTransformers.every(StateTransformer.is)).toBe(true);
    expect(ParticleActions.actions!.every(StateTransformer.is)).toBe(false);
  });
});

describe('a particle list', () => {
  it('loads as one step: one list node (its reader and frames plumbing), its facts, its frames', async () => {
    const before = steps();
    const r = await loadSim();
    await p.settle();
    expect(steps()).toBe(before + 1);
    expect(p.models.scene.roots.value.map((n) => n.kind)).toEqual(['particles']);
    const ref = listIn(r);
    expect(r.made.map((m) => m.kind)).toContain('particles-representation');
    expect(row(ref)).toMatchObject({ format: 'simularium', count: 5, frames: { index: 0, count: 5, playing: false } });
    expect(row(ref).representations.length).toBeGreaterThan(0);
    expect(await value(p.api.particles.list())).toEqual([{ ref, label: row(ref).label, count: 5, frames: 5 }]);
  });

  it('its read params at load (the source form) and again (`set-source`): the node and representations kept', async () => {
    const r = await loadStar({ particleRadius: 40 });
    const ref = listIn(r);
    const params = () => cells().get(ref)!.transform.params as { particleRadius?: number };
    expect(params().particleRadius).toBe(40);
    expect(row(ref)).toMatchObject({ format: 'star', count: 300 });
    expect(row(ref).frames).toBeUndefined();
    const reprs = row(ref).representations;
    await value(p.api.particles.setSource({ ref, params: { particleRadius: 80 } }));
    await p.settle();
    expect(params().particleRadius).toBe(80);
    expect(row(ref).representations).toEqual(reprs);
    const same = await p.api.particles.setSource({ ref, params: { particleRadius: 80 } });
    expect(same).toMatchObject({ ok: true, result: { changed: false } });
    // a list without frames has nothing to play
    const play = await p.api.particles.play({ ref });
    expect(play).toMatchObject({ ok: false, detail: { code: 'struct.particles.no-frames' } });
    // and no tiles to set
    const tiles = await p.api.particles.setTiles({ ref, follow: false });
    expect(tiles).toMatchObject({ ok: false, detail: { code: 'struct.particles.no-tiles' } });
  });
});

describe('frames', () => {
  it('set-frame shows a frame (viewing: no step); past the frames fails', async () => {
    const ref = listIn(await loadSim());
    const before = steps();
    await value(p.api.particles.setFrame({ ref, frame: 2 }));
    await p.settle();
    expect(row(ref).frames).toMatchObject({ index: 2, count: 5 });
    expect(steps()).toBe(before);
    const past = await p.api.particles.setFrame({ ref, frame: 9 });
    expect(past).toMatchObject({ ok: false, detail: { code: 'struct.particles.no-frame' } });
  });

  it('play steps frames on the clock, one player at a time; stop; options', async () => {
    const ref = listIn(await loadSim());
    await value(p.api.particles.setOptions({ ref, secondsPerPass: 0.5 }));
    await value(p.api.particles.play({ ref }));
    expect(row(ref).frames?.playing).toBe(true);
    for (let i = 0; i < 20 && (row(ref).frames?.index ?? 0) === 0; i++) {
      clock.step(50);
      await p.settle({ frames: false });
    }
    expect(row(ref).frames!.index).toBeGreaterThan(0);
    await value(p.api.particles.stop({ ref }));
    expect(row(ref).frames?.playing).toBe(false);
    const again = await p.api.particles.stop({ ref });
    expect(again).toMatchObject({ ok: true, result: { changed: false } });
  });
});

describe('the list commands', () => {
  it('add and set a representation: the type, a color theme, what carries over', async () => {
    const ref = listIn(await loadStar());
    const added = await value<{ ref: string }>(p.api.particles.addRepresentation({ list: ref, type: 'orientation' }));
    type R = { type: { name: string; params: Record<string, unknown> }; colorTheme: { name: string } };
    const params = () => cells().get(added.ref)!.transform.params as R;
    expect(params().type.name).toBe('orientation');
    await value(p.api.particles.setRepresentation({ ref: added.ref, params: { colorTheme: { name: 'uniform' } } }));
    expect(params().colorTheme.name).toBe('uniform');
    await value(p.api.particles.setRepresentation({ ref: added.ref, type: 'spacefill' }));
    expect(params().type.name).toBe('spacefill');
    expect(params().colorTheme.name).toBe('uniform');
    expect(row(ref).representations).toContain(added.ref);
  });

  it('transform by a decorator (no second node) and reset; focus the list or a particle; the eye and remove', async () => {
    const ref = listIn(await loadStar());
    const m = [1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 10, 0, 0, 1];
    await value(p.api.particles.transform({ ref, matrix: m }));
    await p.settle();
    expect(p.models.scene.roots.value.map((n) => n.kind)).toEqual(['particles']);
    const same = await p.api.particles.transform({ ref, matrix: m });
    expect(same).toMatchObject({ ok: true, result: { changed: false } });
    await value(p.api.particles.resetTransform({ ref }));
    const none = await p.api.particles.resetTransform({ ref });
    expect(none).toMatchObject({ ok: true, result: { changed: false } });

    // the camera on the list, or on one particle (no view: the camera model's pending camera)
    await value(p.api.particles.focus({ ref }));
    await value(p.api.particles.focus({ ref, particle: 3 }));
    const past = await p.api.particles.focus({ ref, particle: 300 });
    expect(past).toMatchObject({ ok: false, detail: { code: 'struct.particles.no-particle' } });

    await value(p.api.particles.setVisibility({ ref, visible: false }));
    expect(cells().get(ref)!.state.isHidden).toBe(true);
    await value(p.api.particles.remove({ ref }));
    await p.settle();
    expect(cells().size).toBe(1);
    expect(p.models.particles.value).toEqual([]);
  });

  it("the list's cell: shown, colored, its opacity; the same twice changes nothing", async () => {
    const ref = listIn(await loadSim());
    const cell = row(ref).cell;
    const set = await p.api.particles.setUnitCell({ ref, visible: true, color: '#ff0000', opacity: 0.5 });
    expect(set.ok).toBe(true);
    if (!cell) return;
    const again = await p.api.particles.setUnitCell({ ref, visible: true, color: '#ff0000', opacity: 0.5 });
    expect(again).toMatchObject({ ok: true, result: { changed: false } });
  });

  it('tiles follow the camera only for a tiled list: a move with none runs nothing; a tiled one streams', async () => {
    const last = () => p.behaviors.list().find((b) => b.id === 'particles.behavior.tiles-follow-camera')?.last;
    expect(p.behaviors.list().find((b) => b.id === 'particles.behavior.tiles-follow-camera')).toMatchObject({
      state: 'on',
      owner: 'particles',
    });
    const ref = listIn(await loadStar());
    expect(row(ref).tiled).toBe(false);
    const before = last();
    await value(p.api.camera.set({ camera: { radius: 123 } }));
    await p.settle();
    expect(last()).toBe(before);
    // tiles over the list (the engine's set and view): the next move streams
    const engine = p.host.engine;
    await engine.build().to(ref).apply(ParticleTileSetFromList, {}).apply(ParticleTilesView, {}).commit();
    await p.settle();
    expect(row(ref).tiled).toBe(true);
    await value(p.api.camera.set({ camera: { radius: 77 } }));
    await p.settle();
    expect(last()?.command).toBe('particles.stream-tiles');
    // no view attached: nothing to pick
    const r = await p.api.particles.streamTiles({});
    expect(r).toMatchObject({ ok: true, result: { changed: false } });
    const other = await p.api.particles.streamTiles({ view: 'side' });
    expect(other).toMatchObject({ ok: true, result: { changed: false, message: "No view 'side'" } });
  });
});
