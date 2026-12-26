/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `measurement.add` (one entry for the `add-*`) and the measure tool (`measurement.start`, `.pick`, `.cancel`; plugin ›
// Measurements, Tool) over 1CBS, headless: picks are commands, the last one makes the measurement as one step.

import { clearFontAtlasCache, setCanvasModule } from '@molstar/graphics/geo/geometry/text/font-atlas';
import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { Focus } from '../../focus/index.js';
import { Hover } from '../../hover/index.js';
import { Measurement } from '../index.js';
import { Tools } from '../../tools/index.js';
import { Selection } from '../../selection/index.js';
import {
  clearScene,
  load1cbs,
  type SceneTestPlugin,
  sceneFeatures,
  sceneTestPlugin,
} from '../../../models/_test/scene-fixture.js';
import { QueryLanguages } from '../../../selection/languages.js';
import { fakeFont } from '../../../selection/_test/font.js';

let p: SceneTestPlugin;
let one: Awaited<ReturnType<typeof load1cbs>>;
beforeAll(async () => {
  fakeFont();
  p = await sceneTestPlugin({
    features: [...sceneFeatures(), Hover, QueryLanguages, Selection, Focus, Tools, Measurement],
  });
});
afterAll(async () => {
  await p.dispose();
  setCanvasModule(undefined);
  clearFontAtlasCache();
});
beforeEach(async () => {
  one = await load1cbs(p.engine);
  await p.settle();
});
afterEach(async () => {
  await p.run('measurement.cancel');
  await p.run('selection.clear').catch(() => undefined);
  await clearScene(p.engine);
  await p.settle();
});

const kinds = async () =>
  ((await p.run<readonly { kind: string }[]>('measurement.list')).data ?? []).map((m) => m.kind).sort();
const tool = () => p.models.measureTool.value;
const steps = () => p.models.history.steps.value.length;

describe('measurement.add', () => {
  it('one entry for the add-*: a kind and its targets in order, a step each', async () => {
    await p.run('measurement.add', { kind: 'distance', targets: ['A:1.CA', 'A:2.CA'] });
    await p.run('measurement.add', { kind: 'angle', targets: ['A:1.CA', 'A:2.CA', 'A:3.CA'] });
    await p.run('measurement.add', { kind: 'dihedral', targets: ['A:1.CA', 'A:2.CA', 'A:3.CA', 'A:4.CA'] });
    await p.run('measurement.add', { kind: 'label', targets: ['ligand'] });
    expect(await kinds()).toEqual(['angle', 'dihedral', 'distance', 'label']);
  });

  it('without targets measures from the selection, as the add-* do', async () => {
    await p.run('selection.set', { target: 'A:1.CA', granularity: 'element' });
    await p.run('selection.add', { target: 'A:2.CA', granularity: 'element' });
    await p.run('measurement.add', { kind: 'distance' });
    expect(await kinds()).toEqual(['distance']);
  });

  it('too few targets: refused before anything resolves, naming the field', async () => {
    const r = await p.plugin.commands.run('measurement.add', { kind: 'angle', targets: ['A:1.CA', 'A:2.CA'] });
    expect(r).toMatchObject({ ok: false, code: 'invalid', field: 'targets' });
    expect(r.message).toBe('A angle needs 3 atoms, 2 given');
    expect(r.detail?.code).toBe('struct.measurement.needs-atoms');
    expect(await kinds()).toEqual([]);
  });

  it('a part is a point (v5: the center of a residue): residue to residue, and the residues added to the selection', async () => {
    const r = await p.run('measurement.add', { kind: 'distance', targets: ['A:1', 'A:2'] });
    expect(r.changed).toBe(true);
    expect(await kinds()).toEqual(['distance']);
    // without points: the last two additions, a residue each
    await p.run('selection.set', { target: 'A:10' });
    await p.run('selection.add', { target: 'A:20' });
    const again = await p.run('measurement.add', { kind: 'distance' });
    expect(again.changed).toBe(true);
    expect(await kinds()).toEqual(['distance', 'distance']);
  });

  it('undo of an added measurement removes it; redo brings it back', async () => {
    const before = steps();
    await p.run('measurement.add', { kind: 'distance', targets: ['A:1.CA', 'A:2.CA'] });
    expect(steps()).toBe(before + 1);
    await p.run('history.undo');
    expect(await kinds()).toEqual([]);
    await p.run('history.redo');
    expect(await kinds()).toEqual(['distance']);
  });
});

describe('the measure tool', () => {
  it('start, picks until complete: the last pick makes the measurement as one step', async () => {
    await p.run('measurement.start', { kind: 'angle' });
    expect(tool()).toMatchObject({ kind: 'angle', needs: 3, picks: [] });
    const before = steps();
    expect((await p.run('measurement.pick', { target: 'A:1.CA' })).message).toBe('Picked: 1 pick of 3');
    await p.run('measurement.pick', { target: 'A:2.CA' });
    expect(tool()?.picks).toHaveLength(2);
    // the picks are exact atoms of their structure
    expect(tool()?.picks[0]).toMatchObject({ structures: [one.structure], select: { bundle: expect.anything() } });
    expect(steps()).toBe(before);
    await p.run('measurement.pick', { target: 'A:3.CA' });
    await p.settle();
    expect(tool()).toBeUndefined();
    expect(await kinds()).toEqual(['angle']);
    expect(steps()).toBe(before + 1);
  });

  it('its picks are marked in the order made, until the measurement is made or left', async () => {
    const marked = () =>
      [...p.plugin.models.highlight.marks.value].filter(([o]) => o.startsWith('measure:')).map(([o]) => o);
    await p.run('measurement.start', { kind: 'angle' });
    await p.run('measurement.pick', { target: 'A:1.CA' });
    expect(marked()).toEqual(['measure:1']);
    await p.run('measurement.pick', { target: 'A:2.CA' });
    expect(marked()).toEqual(['measure:1', 'measure:2']);
    const first = p.plugin.models.highlight.marks.value.get('measure:1')!;
    expect(first.map((m) => m.target)).toEqual([tool()!.picks[0]]);
    await p.run('measurement.cancel');
    expect(marked()).toEqual([]);
    await p.run('measurement.start', { kind: 'distance', from: 'A:1.CA' });
    expect(marked()).toEqual(['measure:1']);
    await p.run('measurement.pick', { target: 'A:2.CA' });
    await p.settle();
    expect(marked()).toEqual([]);
  });

  it('a first pick with the start (Measure from here); a label completes at once', async () => {
    await p.run('measurement.start', { kind: 'distance', from: 'A:5.CA' });
    expect(tool()?.picks).toHaveLength(1);
    await p.run('measurement.cancel');
    await p.run('measurement.start', { kind: 'label', from: 'ligand' });
    await p.settle();
    expect(tool()).toBeUndefined();
    expect(await kinds()).toEqual(['label']);
  });

  it('a pick of a part counts (v5: between bounding-sphere centres): an atom to a residue is a distance, never refused', async () => {
    await p.run('measurement.start', { kind: 'distance', from: 'A:5.CA' });
    const r = await p.run('measurement.pick', { target: 'A:6' });
    expect(r.changed).toBe(true);
    await p.settle();
    expect(tool()).toBeUndefined();
    expect(await kinds()).toEqual(['distance']);
  });

  it('a new start cancels the one in progress; Escape on the canvas cancels; no tool: pick is blocked', async () => {
    await p.run('measurement.start', { kind: 'dihedral', from: 'A:1.CA' });
    const r = await p.run('measurement.start', { kind: 'distance' });
    expect(r.message).toContain('the dihedral in progress cancelled');
    expect(tool()).toMatchObject({ kind: 'distance', picks: [] });
    const none = { shift: false, alt: false, control: false, meta: false };
    expect(p.plugin.input.keyInput('escape', none, 'canvas')).toBe('measurement.cancel');
    await p.settle();
    expect(tool()).toBeUndefined();
    // with no tool, Escape goes on (the viewer's ladder, the keys)
    expect(p.plugin.input.keyInput('escape', none, 'canvas')).toBeUndefined();
    const blocked = await p.plugin.commands.run('measurement.pick', { target: 'A:1.CA' });
    expect(blocked).toMatchObject({ ok: false, code: 'blocked' });
  });

  it('a target removed mid-pick: its pick is dropped, the tool waits for another', async () => {
    const two = await load1cbs(p.engine, '1cbs-b');
    await p.settle();
    await p.run('measurement.start', {
      kind: 'distance',
      from: { structures: [two.structure], select: { address: 'A:1.CA' } },
    });
    expect(tool()?.picks).toHaveLength(1);
    await p.run('structure.remove', { structure: two.structure });
    expect(tool()).toMatchObject({ kind: 'distance', picks: [] });
    await p.run('measurement.pick', { target: { structures: [one.structure], select: { address: 'A:1.CA' } } });
    await p.run('measurement.pick', { target: { structures: [one.structure], select: { address: 'A:2.CA' } } });
    await p.settle();
    expect(await kinds()).toEqual(['distance']);
  });

  it('the tool is view state: a start, a pick and a cancel add no step', async () => {
    const before = steps();
    await p.run('measurement.start', { kind: 'distance' });
    await p.run('measurement.pick', { target: 'A:1.CA' });
    await p.run('measurement.cancel');
    expect(steps()).toBe(before);
    expect((await p.run('measurement.cancel')).changed).toBe(false);
  });
  it('the finishing pick inside a group joins it: one step, no deadlock', async () => {
    await p.run('measurement.start', { kind: 'distance', from: 'A:1.CA' });
    const before = steps();
    const r = await p.plugin.commands.group('Measure in a group', async (scope) => {
      const o = await scope.run('measurement.pick', { target: 'A:2.CA' });
      if (!o.ok) throw new Error(o.message);
    });
    expect(r.ok, r.message).toBe(true);
    await p.settle();
    expect(await kinds()).toEqual(['distance']);
    expect(tool()).toBeUndefined();
    expect(steps()).toBe(before + 1);
  });

  it('a failed add: the pick fails with its code, the tool keeps the picks before it', async () => {
    await p.run('measurement.start', { kind: 'distance', from: 'A:1.CA' });
    // no font: the engine makes no label, so no measurement
    setCanvasModule(undefined);
    clearFontAtlasCache();
    try {
      await expect(p.run('measurement.pick', { target: 'A:2.CA' })).rejects.toMatchObject({
        code: 'struct.measurement.failed',
      });
    } finally {
      fakeFont();
    }
    expect(tool()).toMatchObject({ kind: 'distance', picks: [expect.anything()] });
    await p.run('measurement.pick', { target: 'A:2.CA' });
    await p.settle();
    expect(await kinds()).toEqual(['distance']);
  });
});
