/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { RepresentationClip } from '@molstar/plugin/state/helpers/representation-clip';
import { checkConformance } from '../../../commands/conformance.js';
import {
  clearScene,
  load1cbs,
  type SceneTestPlugin,
  sceneFeatures,
  sceneTestPlugin,
} from '../../../models/_test/scene-fixture.js';
import { Selection } from '../../selection/index.js';
import { QueryLanguages } from '../../../selection/languages.js';
import { Tools } from '../../tools/index.js';
import { Clipping } from '../index.js';
import type { CutInfo } from '../index.js';
import { testStructPlugin } from '../../../testing.js';
import { Volume } from '../../volume/index.js';
import { ccp4Map } from '../../volume/_test/fixtures.js';

let p: SceneTestPlugin;
let one: Awaited<ReturnType<typeof load1cbs>>;
beforeAll(async () => {
  p = await sceneTestPlugin({ features: [...sceneFeatures(), QueryLanguages, Selection, Tools, Clipping] });
});
afterAll(() => p.dispose());
beforeEach(async () => {
  one = await load1cbs(p.engine);
  await p.settle();
});
afterEach(() => clearScene(p.engine));

const clipOf = (ref: string) => RepresentationClip.get(p.engine.state.data.cells.get(ref)!.transform.params)!;
const cuts = async () => (await p.run<readonly CutInfo[]>('clipping.list')).data!;

describe('cuts (F-CLIP-1)', () => {
  it('a cut on a target is written into its representations; the same cut again returns the existing', async () => {
    const r = await p.run<{ ref: string }>('clipping.add', { target: 'polymer' });
    expect(r.changed).toBe(true);
    const ref = r.data!.ref;
    expect(clipOf(one.cartoon).objects).toHaveLength(1);
    expect(clipOf(one.cartoon).objects[0]).toMatchObject({ type: 'plane', tag: ref, invert: false });
    expect(clipOf(one.cartoon).variant).toBe('pixel');
    expect(await cuts()).toMatchObject([{ ref, shape: 'plane', representations: [one.cartoon], drawn: false }]);

    const again = await p.run<{ ref: string }>('clipping.add', { target: 'polymer' });
    expect(again.changed).toBe(false);
    expect(again.data!.ref).toBe(ref);
    expect(clipOf(one.cartoon).objects).toHaveLength(1);
  });

  it('a cut made outside the section (the representation’s params written by code) is listed like the others (EC-95)', async () => {
    expect(await cuts()).toEqual([]);
    const cell = p.engine.state.data.cells.get(one.cartoon)!;
    const clip = clipOf(one.cartoon);
    const outside = {
      type: 'sphere' as const,
      invert: false,
      position: [1, 2, 3] as [number, number, number],
      scale: [6, 6, 6] as [number, number, number],
      rotation: clip.objects[0]?.rotation ?? { axis: [0, 1, 0] as [number, number, number], angle: 0 },
      transform: clip.objects[0]?.transform ?? [1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1],
      tag: 'by-code',
    };
    const b = p.engine.build();
    b.to(one.cartoon).update(RepresentationClip.set(cell.transform.params, { ...clip, objects: [outside as never] }));
    await b.commit();
    await p.settle();
    const listed = await cuts();
    expect(listed).toHaveLength(1);
    expect(listed[0]).toMatchObject({ ref: 'by-code', shape: 'sphere', representations: [one.cartoon] });
    // and the section's own commands act on it as on any cut
    await p.run('clipping.remove', { ref: 'by-code' });
    expect(await cuts()).toEqual([]);
  });

  it('every shape places, none or an unknown one is refused, a flip and a place are params', async () => {
    for (const shape of ['sphere', 'cube', 'cylinder', 'infiniteCone'] as const) {
      const r = await p.run<{ ref: string }>('clipping.add', { target: 'polymer', params: { shape } });
      expect(r.changed).toBe(true);
      await p.run('clipping.remove', { ref: r.data!.ref });
    }
    await expect(p.run('clipping.add', { target: 'polymer', params: { shape: 'torus' } })).rejects.toMatchObject({
      code: 'struct.clipping.no-shape',
    });
    const flipped = await p.run<{ ref: string }>('clipping.add', {
      target: 'polymer',
      params: { invert: true, position: [1, 2, 3], direction: [0, 0, 1] },
    });
    expect(clipOf(one.cartoon).objects.at(-1)).toMatchObject({ invert: true, position: [1, 2, 3] });
    await p.run('clipping.remove', { ref: flipped.data!.ref });
  });

  it('a slab and around keep a part: a box through the target facing the viewer, a sphere around it', async () => {
    const ligand = await p.run<{ ref: string }>('clipping.add', { target: 'ligand', place: 'around' });
    const around = (await cuts()).find((c) => c.ref === ligand.data!.ref)!;
    // inverted: what is outside is cut away; the ligand's bounds and 6 Å past them
    expect(around).toMatchObject({ shape: 'sphere', invert: true });
    expect(around.scale[0]).toBeGreaterThan(12);
    expect(around.scale[0]).toBeLessThan(40);
    const slab = await p.run<{ ref: string }>('clipping.add', { place: 'slab' });
    const box = (await cuts()).find((c) => c.ref === slab.data!.ref)!;
    // everything: 12 Å deep along the view (+Z without a camera), wider than what is drawn
    expect(box).toMatchObject({ shape: 'cube', invert: true });
    expect(box.scale[1]).toBeCloseTo(12, 6);
    expect(box.scale[0]).toBeGreaterThan(30);
    box.normal.forEach((x, i) => expect(x).toBeCloseTo([0, 0, 1][i], 6));
    // a small target's slab holds it and its room
    const thick = await p.run<{ ref: string }>('clipping.add', { target: 'ligand', place: 'slab' });
    expect((await cuts()).find((c) => c.ref === thick.data!.ref)!.scale[1]).toBeGreaterThan(12);
    await expect(p.run('clipping.add', { place: 'slab', params: { shape: 'sphere' } })).rejects.toMatchObject({
      code: 'struct.clipping.bad-params',
    });
    await expect(p.run('clipping.add', { place: 'wedge' })).rejects.toMatchObject({ code: 'invalid' });
    await p.run('clipping.clear');
  });

  it('a slab is one step: undone it is gone, redone it is back as it was', async () => {
    const slab = await p.run<{ ref: string }>('clipping.add', { target: 'ligand', place: 'slab' });
    const made = (await cuts()).find((c) => c.ref === slab.data!.ref)!;
    await p.run('history.undo');
    await p.settle();
    expect(await cuts()).toEqual([]);
    await p.run('history.redo');
    await p.settle();
    expect(await cuts()).toMatchObject([{ ref: made.ref, shape: 'cube', invert: true, scale: made.scale }]);
    await p.run('clipping.clear');
  });

  it('place with nothing to place on: an empty selection, no representation of a type, around everything', async () => {
    // nothing selected: the target resolves to nothing
    await expect(p.run('clipping.add', { target: 'selection', place: 'slab' })).rejects.toMatchObject({
      code: 'struct.target.not-found',
    });
    // no representation of the types asked for: nothing to cut
    await expect(
      p.run('clipping.add', { target: 'polymer', types: ['spacefill'], place: 'around' }),
    ).rejects.toMatchObject({ code: 'struct.clipping.no-representation' });
    // around keeps what is around a target: around everything is refused with why
    for (const args of [{ everything: true, place: 'around' }, { place: 'around' }]) {
      await expect(p.run('clipping.add', args)).rejects.toMatchObject({
        code: 'invalid',
        message: expect.stringContaining('name a target or a node'),
      });
    }
    // a node (the polymer's component): placed on what it draws
    const node = await p.run<{ ref: string }>('clipping.add', { node: one.polymer, place: 'around' });
    expect((await cuts()).find((c) => c.ref === node.data!.ref)).toMatchObject({
      shape: 'sphere',
      invert: true,
      representations: [one.cartoon],
    });
    expect(await cuts()).toHaveLength(1);
    await p.run('clipping.clear');
  });

  it('a shape change keeps place, direction and size; update says when nothing changes', async () => {
    const ref = (
      await p.run<{ ref: string }>('clipping.add', { target: 'polymer', params: { shape: 'cube', size: 20 } })
    ).data!.ref;
    const before = clipOf(one.cartoon).objects[0];
    expect((await p.run('clipping.update', { ref, params: { shape: 'sphere' } })).changed).toBe(true);
    const after = clipOf(one.cartoon).objects[0];
    expect(after.type).toBe('sphere');
    expect(Array.from(after.position)).toEqual(Array.from(before.position));
    expect(Array.from(after.scale)).toEqual(Array.from(before.scale));
    expect(after.tag).toBe(ref);
    expect((await p.run('clipping.update', { ref, params: { shape: 'sphere' } })).changed).toBe(false);
    expect((await p.run('clipping.update', { ref, params: { invert: true, size: 30 } })).changed).toBe(true);
    expect(clipOf(one.cartoon).objects[0]).toMatchObject({ invert: true, scale: [30, 30, 30] });
    await expect(p.run('clipping.update', { ref: 'clip-nope', params: {} })).rejects.toMatchObject({
      code: 'struct.clipping.not-found',
    });
  });

  it('the cut is on the representations chosen: a cut taken off one stays on the other', async () => {
    const second = await p.engine.builders.structure.representation.addRepresentation(one.polymer, {
      type: 'ball-and-stick',
    });
    const ref = (await p.run<{ ref: string }>('clipping.add', { target: 'polymer' })).data!.ref;
    expect((await cuts())[0].representations).toEqual([one.cartoon, second.ref]);
    await p.run('clipping.update', { ref, params: { representations: [second.ref] } });
    expect(clipOf(one.cartoon).objects).toHaveLength(0);
    expect(clipOf(second.ref).objects).toHaveLength(1);
    await expect(p.run('clipping.add', { params: { representations: [one.polymer] } })).rejects.toMatchObject({
      code: 'struct.clipping.no-representation',
    });
  });

  it('remove and clear take the cuts out, with what they drew', async () => {
    const a = (await p.run<{ ref: string }>('clipping.add', { target: 'polymer' })).data!.ref;
    await p.run('clipping.add', { target: 'polymer', params: { shape: 'sphere' } });
    await p.run('clipping.show-cut', { ref: a, on: true });
    expect((await cuts()).map((c) => c.drawn)).toEqual([true, false]);
    expect((await p.run('clipping.remove', { ref: a })).changed).toBe(true);
    expect((await cuts()).map((c) => c.shape)).toEqual(['sphere']);
    expect((await p.run('clipping.clear')).changed).toBe(true);
    expect((await p.run('clipping.clear')).changed).toBe(false);
    expect(clipOf(one.cartoon).objects).toHaveLength(0);
  });

  it('a cut is drawn in the scene and the drawing is not cut', async () => {
    const ref = (await p.run<{ ref: string }>('clipping.add', { target: 'polymer' })).data!.ref;
    expect((await p.run('clipping.show-cut', { ref, on: true })).changed).toBe(true);
    expect((await p.run('clipping.show-cut', { ref, on: true })).changed).toBe(false);
    expect((await cuts())[0].drawn).toBe(true);
    expect((await p.run('clipping.show-cut', { ref, on: false })).changed).toBe(true);
    expect((await p.run('clipping.show-cut', { ref, on: false })).changed).toBe(false);
  });

  it('keeps atoms whole against a cut and releases them', async () => {
    const ref = (await p.run<{ ref: string }>('clipping.add', { target: 'polymer' })).data!.ref;
    expect((await p.run('clipping.keep-whole', { ref, on: true, target: 'A:10-12' })).changed).toBe(true);
    expect((await p.run('clipping.keep-whole', { ref, on: true, target: 'A:10-12' })).changed).toBe(false);
    expect((await cuts())[0].kept).toBeGreaterThan(0);
    expect((await p.run('clipping.keep-whole', { ref, on: false, target: 'A:10-12' })).changed).toBe(true);
    expect((await cuts())[0].kept).toBe(0);
    await p.run('clipping.keep-whole', { ref, on: true, target: 'A:10-12' });
    expect((await p.run('clipping.release', { ref })).changed).toBe(true);
    expect((await p.run('clipping.release', { ref })).changed).toBe(false);
    expect((await cuts())[0].kept).toBe(0);
  });

  it('a cut past the engine’s six clipping groups cannot keep atoms whole', async () => {
    let last = '';
    for (let i = 0; i < 7; i++) {
      last = (
        await p.run<{ ref: string }>('clipping.add', {
          target: 'polymer',
          params: { shape: 'sphere', position: [i * 100, 0, 0] },
        })
      ).data!.ref;
    }
    await expect(p.run('clipping.keep-whole', { ref: last, on: true, target: 'A:10-12' })).rejects.toMatchObject({
      code: 'struct.clipping.cannot-keep',
    });
  });

  it('every clipping command conforms: params, results, effect, undo', async () => {
    const ref = (await p.run<{ ref: string }>('clipping.add', { target: 'polymer', params: { shape: 'cube' } })).data!
      .ref;
    const skip = Object.fromEntries(
      p.plugin.commands.commands.value.filter((c) => !c.id.startsWith('clipping.')).map((c) => [c.id, 'not clipping']),
    );
    const findings = await checkConformance(p.plugin, {
      cases: {
        'clipping.add': { target: 'polymer', params: { shape: 'sphere' } },
        'clipping.update': { ref, params: { invert: true } },
        'clipping.remove': { ref },
        'clipping.keep-whole': { ref, on: true, target: 'A:10-12' },
        'clipping.release': { ref },
        'clipping.show-cut': { ref, on: true },
        'clipping.apply': { ref, representations: [one.cartoon], on: true },
        'clipping.settings': { fadeNormal: true },
        'clipping.handles': { ref },
      },
      skip,
    });
    expect(findings).toEqual([]);
  });
});

describe('the area (plugin › Tools › Clipping)', () => {
  const v = (x: ArrayLike<number>) => Array.from(x).map((n) => Math.round(n * 1000) / 1000);
  const cutObject = () => clipOf(one.cartoon).objects[0];

  it('an ellipsoid and an elliptic cylinder: three sizes; a cone its angle; a plane has none', async () => {
    const ref = (await p.run<{ ref: string }>('clipping.add', { target: 'polymer', params: { shape: 'sphere' } })).data!
      .ref;
    await p.run('clipping.update', { ref, params: { scale: [10, 20, 30] } });
    expect(v(cutObject().scale)).toEqual([10, 20, 30]);
    // another shape keeps the three sizes (a box's edges, a cylinder's diameters and height)
    await p.run('clipping.update', { ref, params: { shape: 'cylinder' } });
    expect(v(cutObject().scale)).toEqual([10, 20, 30]);
    await p.run('clipping.update', { ref, params: { size: 12 } });
    expect(v(cutObject().scale)).toEqual([12, 20, 12]);
    await p.run('clipping.update', { ref, params: { shape: 'infiniteCone', angle: 40 } });
    expect((await cuts())[0].angle).toBeCloseTo(40, 6);
    await p.run('clipping.update', { ref, params: { shape: 'plane', scale: [5, 5, 5] } });
    expect(v(cutObject().scale)).toEqual([1, 1, 1]);
  });

  it('normal turns by the shortest turn, twist after it; rotation sets the whole turn; list reads them back', async () => {
    const ref = (await p.run<{ ref: string }>('clipping.add', { target: 'polymer', params: { shape: 'cube' } })).data!
      .ref;
    await p.run('clipping.update', { ref, params: { normal: [1, 0, 0], twist: 30 } });
    let info = (await cuts())[0];
    expect(v(info.normal)).toEqual([1, 0, 0]);
    expect(info.twist).toBeCloseTo(30, 4);
    // a small turn of the axis turns the other axes little (no spin about the axis)
    await p.run('clipping.update', { ref, params: { normal: [1, 0.05, 0] } });
    info = (await cuts())[0];
    expect(Math.abs(info.twist - 30)).toBeLessThan(5);
    await p.run('clipping.update', { ref, params: { rotation: { axis: [0, 0, 1], angle: 90 } } });
    expect(v((await cuts())[0].normal)).toEqual([-1, 0, 0]);
    expect(
      (await p.run('clipping.update', { ref, params: { rotation: { axis: [0, 0, 1], angle: 90 } } })).changed,
    ).toBe(false);
  });

  it('bad vectors, sizes, directions and angles are refused with their field', async () => {
    const ref = (await p.run<{ ref: string }>('clipping.add', { target: 'polymer' })).data!.ref;
    for (const [params, field] of [
      [{ position: [1, 2] }, 'position'],
      [{ normal: [0, 0, 0] }, 'normal'],
      [{ scale: [1, -1, 1] }, 'scale'],
      [{ twist: Number.NaN }, 'twist'],
      [{ angle: 95 }, 'angle'],
      [{ rotation: { axis: [0, 1, 0], angle: Number.POSITIVE_INFINITY } }, 'rotation.angle'],
    ] as const) {
      await expect(p.run('clipping.update', { ref, params })).rejects.toMatchObject({
        code: 'struct.clipping.bad-params',
        data: { field },
      });
    }
  });

  it('apply: a cut on or off a representation, one step; never off the last', async () => {
    const second = await p.engine.builders.structure.representation.addRepresentation(one.polymer, {
      type: 'ball-and-stick',
    });
    const ref = (await p.run<{ ref: string }>('clipping.add', { target: 'polymer', types: ['cartoon'] })).data!.ref;
    expect((await cuts())[0].representations).toEqual([one.cartoon]);
    // what it can be on: each a type and a name
    const can = (
      await p.run<readonly { ref: string; type: string; label: string }[]>('clipping.representations', {
        target: 'polymer',
      })
    ).data!;
    expect(can.map((c) => [c.ref, c.type])).toEqual([
      [one.cartoon, 'cartoon'],
      [second.ref, 'ball-and-stick'],
    ]);
    expect(can[0].label).toMatch(/ of /);
    expect((await p.run('clipping.apply', { ref, representations: [second.ref], on: true })).changed).toBe(true);
    expect((await cuts())[0].representations).toEqual([one.cartoon, second.ref]);
    expect((await p.run('clipping.apply', { ref, representations: [second.ref], on: true })).changed).toBe(false);
    await p.run('clipping.apply', { ref, representations: [one.cartoon], on: false });
    expect((await cuts())[0].representations).toEqual([second.ref]);
    await expect(p.run('clipping.apply', { ref, representations: [second.ref], on: false })).rejects.toMatchObject({
      code: 'struct.clipping.last-representation',
    });
  });

  it('a representation holds 16 cuts at most: another is refused', async () => {
    for (let i = 0; i < 16; i++) {
      await p.run('clipping.add', { target: 'polymer', params: { shape: 'sphere', position: [i * 100, 0, 0] } });
    }
    await expect(
      p.run('clipping.add', { target: 'polymer', params: { shape: 'sphere', position: [-100, 0, 0] } }),
    ).rejects.toMatchObject({ code: 'struct.clipping.full' });
  });

  it('add by node, everything, keeping the target whole; a drawing follows its cut off its host', async () => {
    const byNode = (await p.run<{ ref: string }>('clipping.add', { node: one.polymer, params: { shape: 'sphere' } }))
      .data!.ref;
    expect((await cuts()).find((c) => c.ref === byNode)!.representations).toEqual([one.cartoon]);
    const kept = await p.run<{ ref: string }>('clipping.add', {
      target: 'A:10-12',
      keepWhole: true,
      params: { shape: 'cube' },
    });
    expect((await cuts()).find((c) => c.ref === kept.data!.ref)!.kept).toBeGreaterThan(0);
    await p.run('clipping.clear');
    const second = await p.engine.builders.structure.representation.addRepresentation(one.polymer, {
      type: 'ball-and-stick',
    });
    const ref = (await p.run<{ ref: string }>('clipping.add', { everything: true })).data!.ref;
    await p.run('clipping.show-cut', { ref, on: true });
    const drawingParent = () => {
      const d = p.engine.state.data.cells.values() as Iterable<{
        transform: { ref: string; parent: string; tags?: string[] };
      }>;
      for (const c of d) if (c.transform.tags?.includes(`clip-volume-${ref}`)) return c.transform.parent;
      return undefined;
    };
    expect(drawingParent()).toBe(one.cartoon);
    await p.run('clipping.apply', { ref, representations: [one.cartoon], on: false });
    expect(drawingParent()).toBe(second.ref);
    expect((await cuts())[0].drawn).toBe(true);
  });

  it('settings: variant on the options and every cut representation, solid surface, the ghost in the look, the fade undone', async () => {
    await p.run('clipping.add', { target: 'polymer' });
    const r = await p.run<{ variant: string }>('clipping.settings', { variant: 'instance', solidSurface: false });
    expect(r.changed).toBe(true);
    expect(clipOf(one.cartoon).variant).toBe('instance');
    expect(p.engine.managers.structure.component.state.options.clipObjects.variant).toBe('instance');
    expect(p.engine.managers.structure.component.state.options.solidSurface).toBe(false);
    // a cut written takes the scene's variant
    await p.run('clipping.add', { target: 'polymer', params: { shape: 'sphere' } });
    expect(clipOf(one.cartoon).variant).toBe('instance');
    const same = await p.run('clipping.settings', { variant: 'instance' });
    expect(same.changed).toBe(false);
    expect(same.data).toMatchObject({ variant: 'instance', solidSurface: false, ghost: false });
    await p.run('clipping.settings', { ghost: true, ghostOpacity: 0.3 });
    expect(p.plugin.models.canvas.look().value.clipping.ghost).toMatchObject({ on: true, params: { alpha: 0.3 } });
    // the ghost's look kept while it is off
    await p.run('clipping.settings', { ghost: false });
    expect((await p.run<{ ghostOpacity: number }>('clipping.get-settings')).data!.ghostOpacity).toBe(0.3);
    // the ranges are the params' (0.25 to 1)
    await expect(p.run('clipping.settings', { ghostResolution: 2 })).rejects.toMatchObject({ code: 'invalid' });
    await p.run('clipping.settings', { fadeNormal: true });
    expect(p.plugin.models.clipping.fadeNormal.value).toBe(true);
    await p.run('history.undo');
    expect(p.plugin.models.clipping.fadeNormal.value).toBe(false);
    await p.run('clipping.settings', { variant: 'pixel', solidSurface: true });
  });

  it('drawn in the scene: walls and edges, one drawing a cut, its options changed in place and kept when it moves', async () => {
    const ref = (await p.run<{ ref: string }>('clipping.add', { target: 'polymer', params: { shape: 'cube' } })).data!
      .ref;
    await p.run('clipping.show-cut', { ref, on: true, options: { wallOpacity: 0.4, edges: false } });
    const drawings = () =>
      [...p.engine.state.data.cells.values()].filter((c) => c.transform.tags?.includes(`clip-volume-${ref}`));
    expect(drawings()).toHaveLength(1);
    expect((await cuts())[0].drawing).toMatchObject({ walls: true, wallOpacity: 0.4, edges: false });
    expect((await p.run('clipping.show-cut', { ref, on: true, options: { extent: 2 } })).changed).toBe(true);
    expect(drawings()).toHaveLength(1);
    expect((await cuts())[0].drawing).toMatchObject({ wallOpacity: 0.4, extent: 2 });
    expect((await p.run('clipping.show-cut', { ref, on: true, options: { extent: 2 } })).changed).toBe(false);
    await expect(p.run('clipping.show-cut', { ref, on: true, options: { extent: 9 } })).rejects.toMatchObject({
      code: 'struct.clipping.bad-params',
      data: { field: 'options.extent' },
    });
    // moved off its host: drawn again under the next with its options
    const second = await p.engine.builders.structure.representation.addRepresentation(one.polymer, {
      type: 'ball-and-stick',
    });
    await p.run('clipping.apply', { ref, representations: [second.ref], on: true });
    await p.run('clipping.apply', { ref, representations: [one.cartoon], on: false });
    expect(drawings()).toHaveLength(1);
    expect(drawings()[0].transform.parent).toBe(second.ref);
    expect((await cuts())[0].drawing).toMatchObject({ wallOpacity: 0.4, extent: 2, edges: false });
  });

  it('settings undo: the variant (options and cut representations), the solid surface, the ghost, each one step back', async () => {
    await p.run('clipping.add', { target: 'polymer' });
    const options = () => p.engine.managers.structure.component.state.options;
    const ghost = () => p.plugin.models.canvas.look().value.clipping.ghost.on;
    for (const [args, read, before] of [
      [{ variant: 'instance' }, () => [options().clipObjects.variant, clipOf(one.cartoon).variant], ['pixel', 'pixel']],
      [{ solidSurface: false }, () => options().solidSurface, true],
      [{ ghost: true }, ghost, false],
    ] as const) {
      expect(read()).toEqual(before);
      const steps = p.plugin.models.history.steps.value.length;
      await p.run('clipping.settings', args);
      expect(read()).not.toEqual(before);
      expect(p.plugin.models.history.steps.value.length).toBe(steps + 1);
      await p.run('history.undo');
      expect(read()).toEqual(before);
    }
  });

  it('a slider dragged (one gesture) is one step: settings and a drawing coalesce', async () => {
    const ref = (await p.run<{ ref: string }>('clipping.add', { target: 'polymer' })).data!.ref;
    await p.run('clipping.show-cut', { ref, on: true });
    const steps = p.plugin.models.history.steps.value.length;
    for (const v of [0.2, 0.3, 0.4]) {
      await p.plugin.commands.run('clipping.settings', { ghostOpacity: v }, { gesture: 'g1' });
    }
    for (const v of [0.2, 0.3, 0.4]) {
      await p.plugin.commands.run(
        'clipping.show-cut',
        { ref, on: true, options: { wallOpacity: v } },
        { gesture: 'g2' },
      );
    }
    await p.run('clipping.list');
    await p.run('selection.clear').catch(() => undefined);
    expect(p.plugin.models.history.steps.value.length).toBe(steps + 2);
  });
});

describe('place on a volume (plugin › Tools › Clipping, place)', () => {
  let q: Awaited<ReturnType<typeof testStructPlugin>>;
  beforeAll(async () => {
    q = await testStructPlugin({ features: [QueryLanguages, Selection, Tools, Volume, Clipping] });
  });
  afterAll(() => q.dispose());

  it('a volume loaded alone: Clip this… (a plane), a slab and around on its node cut its representations', async () => {
    const r = await q.api.data.loadVolume({ file: ccp4Map('blob.ccp4') });
    if (!r.ok) throw new Error(r.message);
    const volume = r.value!.made.find((m) => m.kind === 'volume')?.ref;
    const repr = r.value!.made.find((m) => m.kind === 'volume-representation')!.ref;
    for (const [node, place, shape] of [
      [volume ?? repr, undefined, 'plane'],
      [repr, 'slab', 'cube'],
      [repr, 'around', 'sphere'],
    ] as const) {
      const added = await q.api.clipping.add({ node, ...(place ? { place } : {}) });
      expect(added.ok, added.ok ? '' : added.message).toBe(true);
      const cut = (await q.api.clipping.list()).value!.find((c) => c.ref === added.value!.ref)!;
      expect(cut).toMatchObject({ shape, representations: [repr] });
      // its handles: the clip tool on it
      await q.api.tool.set({ tool: 'clip', args: { ref: cut.ref } });
      expect(q.models.clipping.active.value).toBe(cut.ref);
      await q.api.tool.clear();
      await q.api.clipping.remove({ ref: cut.ref });
    }
  });

  it('nothing loaded: refused as nothing loaded', async () => {
    const empty = await testStructPlugin({ features: [QueryLanguages, Selection, Tools, Clipping] });
    expect(await empty.api.clipping.add({ everything: true })).toMatchObject({
      ok: false,
      code: 'blocked',
    });
    await empty.dispose();
  });
});
