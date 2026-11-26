/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import {
  clearScene,
  load1cbs,
  type SceneTestPlugin,
  sceneFeatures,
  sceneTestPlugin,
} from '../../models/_test/scene-fixture.js';
import { clearFontAtlasCache, setCanvasModule } from '@molstar/graphics/geo/geometry/text/font-atlas';
import { fakeFont } from './font.js';
import { standInCanvasHost } from '../../features/canvas/_test/stand-in.js';
import { componentTarget } from '../../features/component/index.js';
import { Focus } from '../../features/focus/index.js';
import { Measurement } from '../../features/measurement/index.js';
import { Tools } from '../../features/tools/index.js';
import { Selection } from '../../features/selection/index.js';
import { QueryLanguages } from '../languages.js';

// Focus (plugin › Focus), components from targets and the selection (plugin › Scene › Components), measurements by
// exact atoms (plugin › Measurements).
let p: SceneTestPlugin;
let one: Awaited<ReturnType<typeof load1cbs>>;
beforeAll(async () => {
  p = await sceneTestPlugin({ features: [...sceneFeatures(), QueryLanguages, Selection, Focus, Tools, Measurement] });
});
afterAll(() => p.dispose());
beforeEach(async () => {
  one = await load1cbs(p.engine);
  await p.settle();
});
afterEach(async () => {
  await p.run('selection.clear').catch(() => undefined);
  await p.run('focus.clear').catch(() => undefined);
  await clearScene(p.engine);
  await p.settle();
});

const focus = () => p.models.focus;
const cellAtoms = (ref: string) =>
  (p.engine.state.data.cells.get(ref)!.obj?.data as Structure | undefined)?.elementCount;

describe('focus', () => {
  it('focuses a target, transient; the same again changes nothing; clear (F-FOCUS-1)', async () => {
    const steps = p.models.history.steps.value.length;
    expect((await p.run('focus.set', { target: 'ligand' })).changed).toBe(true);
    expect(focus().current.value?.target).toEqual({ select: { keyword: 'ligand' } });
    expect(focus().current.value?.options).toMatchObject({ surroundings: 5, frame: true });
    // named as v5's focus named it, not by the keyword
    expect(focus().current.value?.label).toMatch(/^REA 200/);
    expect((await p.run('focus.set', { target: 'ligand' })).changed).toBe(false);
    expect(p.models.history.steps.value.length).toBe(steps);
    expect(p.engine.managers.structure.focus.current?.loci).toBeDefined();
    // the focused structure is the current one (F-STRUCT-8)
    expect(p.models.scene.currentRule.value).toBe('focused');
    expect((await p.run('focus.clear')).changed).toBe(true);
    expect((await p.run('focus.clear')).changed).toBe(false);
  });

  it('a refocus with other options keeps the camera; turning frame on frames', async () => {
    const standIn = standInCanvasHost();
    const engine = p.engine as { canvas3d?: unknown };
    engine.canvas3d = standIn.canvas3d;
    const framed = vi.spyOn(p.engine.managers.camera, 'focusLoci');
    try {
      await p.run('focus.set', { target: 'ligand' });
      expect(framed).toHaveBeenCalledTimes(1);
      expect((await p.run('focus.set', { target: 'ligand', surroundings: 8 })).changed).toBe(true);
      expect(focus().current.value?.options.surroundings).toBe(8);
      expect(framed).toHaveBeenCalledTimes(1);
      await p.run('focus.set', { target: 'ligand', surroundings: 8, frame: false });
      await p.run('focus.set', { target: 'ligand', surroundings: 8, frame: true });
      expect(framed).toHaveBeenCalledTimes(2);
      await p.run('focus.set', { target: 'A:5' });
      expect(framed).toHaveBeenCalledTimes(3);
    } finally {
      framed.mockRestore();
      engine.canvas3d = undefined;
    }
  });

  it('the history lists recent foci newest first; focus again picks one (F-FOCUS-2)', async () => {
    await p.run('focus.set', { target: 'ligand' });
    await p.run('focus.set', { target: 'A:5' });
    await p.run('focus.set', { target: 'ligand' });
    const h = await p.run<readonly unknown[]>('focus.history');
    expect(h.data?.slice(0, 2)).toEqual([{ select: { keyword: 'ligand' } }, { select: { address: 'A:5' } }]);
    await p.run('focus.again', { index: 1 });
    expect(focus().current.value?.target).toEqual({ select: { address: 'A:5' } });
  });

  it('focusing the selection stores what it selects now, not the live selection', async () => {
    await p.run('selection.set', { target: 'A:3' });
    await p.run('focus.set', { target: 'selection' });
    expect(focus().current.value?.target.select).toEqual({ address: 'A:3' });
  });

  it('EC-276: a focus whose structure goes clears; its history entry stays', async () => {
    await p.run('focus.set', { target: 'ligand' });
    await p.run('structure.remove', { structure: one.structure });
    expect(focus().current.value).toBeUndefined();
    expect(focus().history.value).toContainEqual({ select: { keyword: 'ligand' } });
    const r = await p.plugin.commands.run('focus.again');
    expect(r.ok).toBe(false);
  });

  it('a switch clears the focus (the model’s); `focus.behavior.on-switch` focuses its target again, on undo too', async () => {
    const target = { select: { keyword: 'ligand' } };
    await p.run('focus.set', { target: 'ligand' });
    await p.run('structure.set-assembly', { structure: one.structure, assembly: 'model' });
    expect(focus().current.value).toBeUndefined();
    expect(focus().lost?.target).toEqual(target);
    await p.run('history.undo');
    expect(p.plugin.behaviors.enabled('focus.behavior.on-switch')).toBe(false);
    await p.plugin.behaviors.setEnabled('focus.behavior.on-switch', true);
    try {
      // a move that cleared no focus does not bring back one cleared before (while it was off)
      await p.run('history.redo');
      await p.settle();
      expect(focus().current.value).toBeUndefined();
      await p.run('history.undo');
      await p.settle();
      expect(focus().current.value).toBeUndefined();
      await p.run('focus.set', { target: 'ligand' });
      await p.run('structure.set-assembly', { structure: one.structure, assembly: 'model' });
      await p.settle();
      expect(focus().current.value?.target).toEqual(target);
      await p.run('history.undo');
      await p.settle();
      expect(focus().current.value?.target).toEqual(target);
      expect(p.plugin.behaviors.list().find((b) => b.id === 'focus.behavior.on-switch')?.last).toMatchObject({
        command: 'focus.set',
        outcome: { ok: true },
      });
    } finally {
      await p.plugin.behaviors.setEnabled('focus.behavior.on-switch', false);
    }
  });

  it('keep this view: the focus made a component, an undo step (F-FOCUS-8)', async () => {
    const none = await p.plugin.commands.run('focus.keep');
    expect(!none.ok && none.detail?.code).toBe('struct.focus.none');
    await p.run('focus.set', { target: 'ligand' });
    const r = await p.run<{ ref: string }>('focus.keep');
    expect(componentTarget(p.engine, r.data!.ref)?.select).toMatchObject({ around: { keyword: 'ligand' }, radius: 5 });
    expect(cellAtoms(r.data!.ref)).toBeGreaterThan(22);
    expect((await p.run('focus.keep')).changed).toBe(false);
  });
});

describe('components from targets', () => {
  it('a component from the selection holds its address, never the live selection (EC-279)', async () => {
    await p.run('selection.set', { target: 'A:10-20' });
    const r = await p.run<{ ref: string }>('component.add', { target: 'selection', label: 'Loop' });
    expect(componentTarget(p.engine, r.data!.ref)).toEqual({ select: { address: 'A:10-20' } });
    await p.run('selection.set', { target: 'ligand' });
    expect(cellAtoms(r.data!.ref)).toBe(p.plugin.targets.resolve('A:10-20').count.atoms);
  });

  it('a component from a PyMOL query or an extension-less keyword compiles through the target reader', async () => {
    const r = await p.run<{ ref: string }>('component.add', { target: 'resn REA' });
    expect(cellAtoms(r.data!.ref)).toBe(22);
    const h = await p.run<{ ref: string }>('component.add', { target: 'hydrogens' });
    expect(componentTarget(p.engine, h.data!.ref)).toEqual({ select: { keyword: 'hydrogens' } });
  });

  it('modify without a target modifies by the selection; EC-70: an empty one says to select first', async () => {
    const r = await p.run<{ ref: string }>('component.add', { target: 'ligand' });
    await expect(p.run('component.modify', { ref: r.data!.ref, by: 'union' })).rejects.toMatchObject({
      code: 'struct.selection.empty',
    });
    await p.run('selection.set', { target: 'A:1' });
    await p.run('component.modify', { ref: r.data!.ref, by: 'union' });
    expect(cellAtoms(r.data!.ref)).toBe(22 + p.plugin.targets.resolve('A:1').count.atoms);
  });
});

describe('measurements', () => {
  beforeAll(fakeFont);
  afterAll(() => {
    setCanvasModule(undefined);
    clearFontAtlasCache();
  });

  it('a measurement the engine fails to make is said, not reported as made', async () => {
    setCanvasModule(undefined);
    clearFontAtlasCache();
    try {
      await expect(p.run('measurement.add-distance', { a: 'A:1.CA', b: 'A:2.CA' })).rejects.toMatchObject({
        code: 'struct.measurement.failed',
      });
    } finally {
      fakeFont();
    }
  });

  it('a distance from two atoms by address, a scene node; the same again does not duplicate (F-MEAS-1, F-MEAS-2)', async () => {
    const r = await p.run<{ ref: string }>('measurement.add-distance', { a: 'A:1.CA', b: 'A:2.CA' });
    expect(p.models.scene.get(r.data!.ref)?.kind).toBe('measurement');
    const again = await p.run<{ ref: string }>('measurement.add-distance', { a: 'A:1.CA', b: 'A:2.CA' });
    expect(again).toMatchObject({ changed: false, data: { ref: r.data!.ref } });
    const list = await p.run<readonly { ref: string; kind: string }[]>('measurement.list');
    expect(list.data).toEqual([expect.objectContaining({ ref: r.data!.ref, kind: 'distance' })]);
    expect((await p.run('measurement.set-visibility', { ref: r.data!.ref, visible: false })).changed).toBe(true);
    await p.run('measurement.remove', { ref: r.data!.ref });
    expect((await p.run<readonly unknown[]>('measurement.list')).data).toEqual([]);
  });

  it('measures from the atoms added to the selection, in order; a range says what it needs', async () => {
    await p.run('selection.set', { target: 'A:1.CA', granularity: 'element' });
    await p.run('selection.add', { target: 'A:2.CA', granularity: 'element' });
    await p.run('selection.add', { target: 'A:3.CA', granularity: 'element' });
    const angle = await p.run<{ ref: string }>('measurement.add-angle');
    expect(p.models.scene.get(angle.data!.ref)?.kind).toBe('measurement');
    await p.run('measurement.add-dihedral').catch((e) => expect(e.code).toBe('struct.measurement.needs-atoms'));
    await p.run('selection.set', { target: 'A:1-5' });
    await expect(p.run('measurement.add-distance')).rejects.toMatchObject({
      code: 'struct.measurement.needs-atoms',
      message: 'A distance needs 2 atoms',
    });
  });

  it('a label, an orientation and a plane of the selection; options are set once', async () => {
    await p.run('selection.set', { target: 'ligand' });
    for (const id of ['measurement.add-label', 'measurement.add-orientation', 'measurement.add-plane']) {
      expect((await p.run(id)).changed).toBe(true);
    }
    expect((await p.run<readonly unknown[]>('measurement.list')).data).toHaveLength(3);
    expect((await p.run('measurement.set-options', { values: { distanceUnitLabel: 'nm' } })).changed).toBe(true);
    expect((await p.run('measurement.set-options', { values: { distanceUnitLabel: 'nm' } })).changed).toBe(false);
    await p.run('measurement.set-options', { values: { distanceUnitLabel: 'Å' } });
  });

  it('a point that names a residue is a point (its center, as v5); a missing point still needs atoms', async () => {
    expect((await p.run('measurement.add-distance', { a: 'A:1', b: 'A:2' })).changed).toBe(true);
    await expect(p.run('measurement.add-distance', { a: 'A:1' })).rejects.toMatchObject({
      code: 'struct.measurement.needs-atoms',
    });
  });
});
