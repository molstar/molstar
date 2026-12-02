/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { StateTree } from '@molstar/core/state';
import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { manualClock } from '../../../engine/ports.js';
import { transientCells } from '../../../engine/transient-cells.js';
import {
  clearScene,
  load1cbs,
  type SceneTestPlugin,
  sceneFeatures,
  sceneTestPlugin,
} from '../../../models/_test/scene-fixture.js';
import { Snapshots } from '../../snapshots/index.js';
import { Animation } from '../index.js';
import { Effects } from '../../effects/index.js';

// v5's state animations as commands (plugin › Canvas › Animation), stepped on a manual clock: the cells they make are a drawing
// (not the document, never a step) and gone when they stop.
const clock = manualClock();
let p: SceneTestPlugin;
let one: Awaited<ReturnType<typeof load1cbs>>;
beforeAll(async () => {
  p = await sceneTestPlugin({ features: [...sceneFeatures(), Snapshots, Animation], clock });
});
afterAll(() => p.dispose());
beforeEach(async () => {
  one = await load1cbs(p.engine);
});
afterEach(async () => {
  await p.plugin.commands.run('animation.stop', {});
  // the snapshots a test took go too: the refusal of an interpolation counts them (any order, `--sequence.shuffle`)
  await p.run('snapshot.clear', { confirm: true });
  await clearScene(p.engine);
});

const state = () => p.engine.state.data;
const document = () =>
  JSON.stringify(StateTree.toJSON(transientCells(state())?.withoutTransient(state().tree) ?? state().tree));
const cells = (name: string) =>
  [...state().cells.values()].filter((c) => c.transform.transformer.definition.name === name);
/** Frames: the clock moved by `ms`, then the animation's frame applied. */
async function step(ms: number) {
  // headless there is no canvas to wake the loop: the frame is asked for here (a canvas's start wakes it)
  p.plugin.host.loop.requestFrame();
  clock.step(ms);
  await p.plugin.host.loop.lastTick;
  await p.settle();
}
const playing = () => p.models.animation.playing.value;
const Unwind = 'unwind-structure-assembly-representation-3d';

describe('animation.play and animation.stop (F-ANIM-3)', () => {
  it('unwind plays once on the clock: cells under each representation (a drawing), t to 1, then gone and stopped', async () => {
    const start = document();
    const steps = p.models.history.steps.value.length;
    await p.run('animation.play', { animation: 'unwind', durationMs: 1000, loop: false });
    expect(playing()).toBe('unwind');
    expect(cells(Unwind)).toHaveLength(1);
    // the cell is the drawing: the document is what it was, and the run was no step
    expect(document()).toBe(start);
    expect(p.models.history.steps.value.length).toBe(steps);
    await step(0);
    await step(500);
    const t = (cells(Unwind)[0].transform.params as { t: number }).t;
    expect(t).toBeGreaterThan(0.3);
    expect(t).toBeLessThan(0.7);
    await step(700);
    await step(10);
    expect(cells(Unwind)).toHaveLength(0);
    expect(playing()).toBeUndefined();
    expect(document()).toBe(start);
  });

  it('the loop keeps playing past one cycle; stop takes the cells away and says so when nothing plays', async () => {
    await p.run('animation.play', { animation: 'unwind', durationMs: 400 });
    await step(0);
    await step(300);
    await step(300);
    expect(playing()).toBe('unwind');
    expect(cells(Unwind)).toHaveLength(1);
    const stopped = await p.run('animation.stop', {});
    expect(stopped.changed).toBe(true);
    expect(playing()).toBeUndefined();
    expect(cells(Unwind)).toHaveLength(0);
    expect((await p.run('animation.stop', {})).changed).toBe(false);
  });

  it('spin takes its axis and origin (v5’s transformer params), one animation at a time; a set effect is never taken away', async () => {
    await p.run('structure.unwind', {}).catch(() => undefined);
    await p.run('animation.play', { animation: 'spin', durationMs: 1000, axis: 'b', origin: [1, 2, 3] });
    const spin = cells('spin-structure-representation-3d')[0].transform.params as {
      axis: { name: string; params: { principalAxis?: string } };
      origin: { name: string; params: { vector?: number[] } };
    };
    expect(spin.axis).toEqual({ name: 'structure', params: { principalAxis: 'dirB' } });
    expect(spin.origin.name).toBe('custom');
    expect([...spin.origin.params.vector!]).toEqual([1, 2, 3]);
    expect(playing()).toBe('spin');
    // another play stops this one first
    await p.run('animation.play', { animation: 'explode', durationMs: 1000 });
    expect(playing()).toBe('explode');
    expect(cells('spin-structure-representation-3d')).toHaveLength(0);
    await p.run('animation.stop', {});
  });

  it('a set effect is never driven: the same animation is refused, the effect’s t is as it was after play and stop', async () => {
    const q = await sceneTestPlugin({ features: [...sceneFeatures(), Snapshots, Animation, Effects], clock });
    const e1 = await load1cbs(q.engine);
    await q.run('structure.explode', { t: 0.4 });
    const cell = () =>
      [...q.engine.state.data.cells.values()].find(
        (c) => c.transform.transformer.definition.name === 'explode-structure-representation-3d',
      )!;
    await expect(q.run('animation.play', { animation: 'explode', durationMs: 400 })).rejects.toMatchObject({
      code: 'struct.animation.effect-set',
    });
    expect(cell().transform.params).toEqual({ t: 0.4 });
    // another animation plays beside it, and leaves it
    await q.run('animation.play', { animation: 'spin', durationMs: 400 });
    await q.run('animation.stop', {});
    expect(cell().transform.params).toEqual({ t: 0.4 });
    // nothing shown: nothing to animate, said
    await q.run('representation.remove', { ref: e1.cartoon });
    await q.run('structure.explode', { t: 0 }).catch(() => undefined);
    await expect(q.run('animation.play', { animation: 'spin' })).rejects.toMatchObject({
      code: 'struct.animation.cannot',
    });
    await q.dispose();
  });

  it('refuses what cannot play with its code: an unknown name, the interpolation of fewer than two snapshots', async () => {
    await expect(p.run('animation.play', { animation: 'tumble' })).rejects.toBeTruthy();
    await expect(p.run('animation.play', { animation: 'interpolate' })).rejects.toMatchObject({
      code: 'struct.animation.cannot',
    });
  });

  it('the interpolation plays between two snapshots, once they are there', async () => {
    await p.run('snapshot.add', {});
    await p.run('representation.update', { ref: one.cartoon, path: 'type.params.alpha', value: 0.5 });
    await p.run('snapshot.add', {});
    await p.run('animation.play', { animation: 'interpolate', durationMs: 500 });
    expect(playing()).toBe('interpolate');
    await step(0);
    await step(250);
    expect(playing()).toBe('interpolate');
    expect((await p.run('animation.stop', {})).changed).toBe(true);
  });
});

void one;
