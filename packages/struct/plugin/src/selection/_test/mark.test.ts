/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The selection's mark kept readable (plugin › Selection › Marks): resolved against the colors the selection is drawn
// in, an outline only where the person colored the selection.

import { Color } from '@molstar/core/util/color';
import { State } from '@molstar/core/reactive';
import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { engineLook } from '../../features/canvas/look.js';
import { lazyMarkContrast, Selection } from '../../features/selection/index.js';
import { clearScene, type SceneTestPlugin, sceneFeatures, sceneTestPlugin } from '../../models/_test/scene-fixture.js';
import { cif1cbs } from '../../engine/_test/fixture.js';
import { QueryLanguages } from '../languages.js';
import { contrastingMark, MarkAlternatives, MarkHueGap, nearest, resolveMark } from '../mark.js';

const look = engineLook().marking;
const green = Color(look.selectColor);
const blue = Color(0x1f4fd6);

describe('the mark’s color', () => {
  it('the look’s selection color where its hue stands out; else the first alternative that does', () => {
    expect(contrastingMark(green, [blue])).toBe(green);
    // on a grey every hue reads
    expect(contrastingMark(green, [Color(0x909090)])).toBe(green);
    // the engine's green on 1CBS's teal cartoon (the walk's "green on green"): amber
    expect(contrastingMark(green, [Color(0x1b9e77)])).toBe(MarkAlternatives[0]);
    // on a green one amber is too near too: sky blue
    expect(contrastingMark(green, [Color(0x2ee81a)])).toBe(MarkAlternatives[1]);
    // green and blue both drawn: one apart from both
    const c = contrastingMark(green, [Color(0x2ee81a), Color(0x00a0ff)]);
    expect(nearest(c, [Color(0x2ee81a), Color(0x00a0ff)])).toBeGreaterThanOrEqual(MarkHueGap);
  });

  it('none over the look’s when it reads; a painted selection: an outline only (no tint), in a color apart', () => {
    expect(resolveMark({ colors: [blue], painted: false }, look)).toBeUndefined();
    expect(resolveMark({ colors: [], painted: false }, look)).toBeUndefined();
    const painted = resolveMark({ colors: [blue], painted: true }, look)!;
    expect(painted).toMatchObject({ selectColor: green, selectStrength: 0 });
    const onGreen = resolveMark({ colors: [Color(0x2ee81a)], painted: false }, look)!;
    expect(onGreen).toMatchObject({ selectColor: MarkAlternatives[1], selectStrength: look.selectStrength });
    expect(onGreen.selectEdgeColor).toBe(Color.darken(MarkAlternatives[1], 1));
  });
});

let p: SceneTestPlugin;
beforeAll(async () => {
  p = await sceneTestPlugin({ features: [...sceneFeatures(), QueryLanguages, Selection] });
});
afterAll(() => p.dispose());
afterEach(async () => {
  await p.run('canvas.set', { look: { marking: { adaptive: false } } });
  await p.run('selection.clear').catch(() => undefined);
  await clearScene(p.engine);
  await p.settle();
});

/** 1CBS's polymer as a cartoon in one uniform color. */
async function loadIn(color: Color) {
  const e = p.engine;
  const data = await e.builders.data.rawData({ data: cif1cbs(), label: '1cbs' });
  const trajectory = await e.builders.structure.parseTrajectory(data, 'mmcif');
  const model = await e.builders.structure.createModel(trajectory);
  const structure = await e.builders.structure.createStructure(model);
  const polymer = await e.builders.structure.tryCreateComponentStatic(structure, 'polymer');
  await e.builders.structure.representation.addRepresentation(polymer!, {
    type: 'cartoon',
    color: 'uniform',
    colorParams: { value: color },
  });
  await p.settle();
  return structure.ref;
}

const shown = () => p.models.canvas.shownMark.value;

describe('the mark on the canvas (models.canvas.shownMark)', () => {
  it('off by default (plugin › Selection › Marks): the look’s colors exactly as set; on, a green cartoon marks in sky blue, a blue one in the look’s green', async () => {
    const ref = await loadIn(Color(0x2ee81a));
    expect(p.models.canvas.look().value.marking.adaptive).toBe(false);
    await p.run('selection.set', { target: { structures: [ref], select: { address: 'A:10' } } });
    await p.settle();
    expect(shown()).toBeUndefined();
    // turned on (Settings › Marking): adapted to what is drawn, at once; off again, the look's
    await p.run('canvas.set', { look: { marking: { adaptive: true } } });
    await p.settle();
    expect(shown()?.selectColor).toBe(MarkAlternatives[1]);
    await p.run('canvas.set', { look: { marking: { adaptive: false } } });
    await p.settle();
    expect(shown()).toBeUndefined();
    await p.run('canvas.set', { look: { marking: { adaptive: true } } });
    await p.settle();
    expect(shown()?.selectColor).toBe(MarkAlternatives[1]);
    await p.run('selection.clear');
    await p.settle();
    expect(shown()).toBeUndefined();
    await clearScene(p.engine);
    const other = await loadIn(blue);
    await p.run('selection.set', { target: { structures: [other], select: { address: 'A:10' } } });
    await p.settle();
    expect(shown()).toBeUndefined();
  });

  it('on, a color applied to the selection: the mark an outline only, so the color reads; a new selection tints again', async () => {
    await p.run('canvas.set', { look: { marking: { adaptive: true } } });
    const ref = await loadIn(blue);
    await p.run('selection.set', { target: { structures: [ref], select: { address: 'A:10-12' } } });
    await p.run('representation.color', { target: 'selection', color: 0xff00ff });
    await p.settle();
    expect(shown()).toMatchObject({ selectStrength: 0 });
    // the canvas's view draws it over the look (the look itself unchanged: nothing saved, no step)
    expect(p.models.canvas.look().value.marking.selectStrength).toBe(look.selectStrength);
    await p.run('selection.set', { target: { structures: [ref], select: { address: 'A:40' } } });
    await p.settle();
    expect(shown()).toBeUndefined();
  });
});

describe('the mark’s chunk (plugin › Selection › Marks)', () => {
  it('loaded at the first selection; a failed load is caught and the next selection tries again', async () => {
    const parts = new State<ReadonlyMap<string, unknown>>(new Map());
    const started = vi.fn(() => () => {});
    const load = vi
      .fn()
      .mockRejectedValueOnce(new Error('offline'))
      .mockResolvedValue({ selectionMarkContrast: started });
    const ctx = { models: { selection: { parts } }, settle: { add: () => () => {} } } as never;
    const off = lazyMarkContrast(ctx, {} as never, load);
    expect(load).not.toHaveBeenCalled();
    parts.set(new Map([['s', {}]]));
    await new Promise((r) => setTimeout(r, 0));
    expect(load).toHaveBeenCalledTimes(1);
    expect(started).not.toHaveBeenCalled();
    parts.set(
      new Map([
        ['s', {}],
        ['t', {}],
      ]),
    );
    await new Promise((r) => setTimeout(r, 0));
    expect(load).toHaveBeenCalledTimes(2);
    expect(started).toHaveBeenCalledTimes(1);
    // started: no further load
    parts.set(new Map([['u', {}]]));
    await new Promise((r) => setTimeout(r, 0));
    expect(load).toHaveBeenCalledTimes(2);
    off();
  });
});
