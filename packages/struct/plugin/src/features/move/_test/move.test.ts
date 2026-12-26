/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { Mat4 } from '@molstar/core/math/linear-algebra';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { PluginStateTransform, PluginStateObject as SO } from '@molstar/engine/state/objects';
import { BoxShape3D } from '@molstar/engine/state/transforms/shape/box';
import { ShapeRepresentation3D } from '@molstar/engine/state/transforms/shape/representation';
import { checkConformance } from '../../../commands/conformance.js';
import {
  clearScene,
  load1cbs,
  type SceneTestPlugin,
  sceneFeatures,
  sceneTestPlugin,
} from '../../../models/_test/scene-fixture.js';
import { Shape } from '../../shape/index.js';
import { Tools } from '../../tools/index.js';
import type { StructPluginInternals } from '../../../plugin.js';
import { testStructPlugin } from '../../../testing.js';
import { Volume } from '../../volume/index.js';
import { ccp4Map } from '../../volume/_test/fixtures.js';
import type { StructFeature } from '../../../spec.js';
import { Move } from '../index.js';

let p: SceneTestPlugin;
let headless: SceneTestPlugin;
let one: Awaited<ReturnType<typeof load1cbs>>;
beforeAll(async () => {
  p = await sceneTestPlugin({ features: [...sceneFeatures(), Shape, Tools, Move] });
  headless = await sceneTestPlugin({ features: [...sceneFeatures(), Shape, Tools, Move] });
});
afterAll(async () => {
  await p.dispose();
  await headless.dispose();
});
beforeEach(async () => {
  one = await load1cbs(p.engine);
  await p.settle();
});
afterEach(() => clearScene(p.engine));

const shift = (x: number) => Mat4.fromTranslation(Mat4(), [x, 0, 0]);
const matrixOf = async (ref: string) =>
  Mat4.fromArray(Mat4(), (await p.run<{ matrix: number[] }>('move.pose', { ref })).data!.matrix, 0);
const steps = () => p.models.history.steps.value.length;

describe('move (F-MOVE-1)', () => {
  it('headless the handles have no canvas to be drawn on: the model says where they would be', async () => {
    expect((await headless.run('move.start', { ref: 'x' }).catch((e) => e)).code).toBe('struct.scene.not-found');
    expect((await headless.run('move.end')).changed).toBe(false);
  });

  it('asked again while its chunk loads: the last asked wins', async () => {
    const active = () => p.models.move.active.value?.ref;
    // each asked in the same turn: the start's chunk is still on its way
    const [begun, ended] = await Promise.all([p.run('move.start', { ref: one.structure }), p.run('move.end')]);
    expect(active()).toBeUndefined();
    expect([begun.changed, ended.changed]).toEqual([false, true]);

    const both = await Promise.all([
      p.run('move.start', { ref: one.structure }),
      p.run('move.end'),
      p.run('move.start', { ref: one.structure }),
    ]);
    expect(active()).toBe(one.structure);
    expect(both[2].changed).toBe(true);

    // the other's start on its way: the end hides the handles shown, and none come after
    await Promise.all([p.run('move.start', { ref: one.polymer }), p.run('move.end')]);
    expect(active()).toBeUndefined();
    expect((await p.run('move.end')).changed).toBe(false);
  });

  it('the handles are on one structure at a time; the model says where they are drawn', async () => {
    expect(p.models.move.active.value).toBeUndefined();
    expect((await p.run('move.start', { ref: one.structure })).changed).toBe(true);
    expect(p.models.move.active.value).toMatchObject({
      ref: one.structure,
      kind: 'structure',
      transform: 'structure.transform',
    });
    expect(Mat4.isIdentity(await matrixOf(one.structure))).toBe(true);
    expect((await p.run('move.start', { ref: one.structure })).changed).toBe(false);
    await p.run('structure.transform', { structure: one.structure, matrix: shift(4) });
    expect(Mat4.areEqual(await matrixOf(one.structure), shift(4), 0)).toBe(true);
    await expect(p.run('move.start', { ref: one.cartoon })).rejects.toMatchObject({ code: 'struct.scene.not-found' });
    expect((await p.run('move.end')).changed).toBe(true);
    expect((await p.run('move.end')).changed).toBe(false);
  });

  it('a move dragged is one step: structure.transform with a gesture, its undo puts the structure back', async () => {
    await p.run('move.start', { ref: one.structure });
    const before = steps();
    for (const x of [1, 2, 3, 4]) {
      const r = await p.plugin.commands.run(
        'structure.transform',
        { structure: one.structure, matrix: shift(x) },
        { gesture: 'move-1' },
      );
      expect(r.ok).toBe(true);
    }
    await p.settle();
    // a release is the next command of another kind: it closes the gesture
    await p.plugin.commands.run('structure.transform', { structure: one.structure, matrix: shift(5) });
    expect(steps()).toBe(before + 2);
    await p.run('history.undo');
    expect(Mat4.areEqual(await matrixOf(one.structure), shift(4), 0)).toBe(true);
    await p.run('history.undo');
    expect(Mat4.isIdentity(await matrixOf(one.structure))).toBe(true);
  });

  it('a shape is moved by the handles too, and they leave a node that is removed', async () => {
    const provider = p.engine.build().toRoot().apply(BoxShape3D, {});
    const repr = provider.apply(ShapeRepresentation3D, {});
    await provider.commit();
    await p.settle();
    await p.run('move.start', { ref: repr.ref });
    expect(p.models.move.active.value).toMatchObject({ kind: 'shape', transform: 'shape.transform' });
    await p.run('shape.transform', { ref: repr.ref, matrix: shift(2) });
    expect(Mat4.areEqual(await matrixOf(repr.ref), shift(2), 0)).toBe(true);
    await p.run('shape.remove', { ref: repr.ref });
    expect(p.models.move.active.value).toBeUndefined();
  });

  it('conforms: params, results, effect', async () => {
    const skip = Object.fromEntries(
      p.plugin.commands.commands.value.filter((c) => !c.id.startsWith('move.')).map((c) => [c.id, 'not move']),
    );
    const cases = {
      'move.start': { ref: one.structure },
      'move.pose': { ref: one.structure },
      'move.set': { ref: one.structure, position: [1, 2, 3] },
      'move.nudge': { ref: one.structure, by: [1, 0, 0] },
      'move.reset': { ref: one.structure },
    };
    const findings = await checkConformance(p.plugin, { cases, skip });
    expect(findings).toEqual([]);
  });
});

describe('move.start of a volume (F-MOVE-1)', () => {
  const compose = async (volume: typeof Volume) =>
    (await testStructPlugin({ features: [volume, Shape, Tools, Move] })) as StructPluginInternals;
  const load = async (q: StructPluginInternals) => {
    const r = await q.api.data.loadVolume({ file: ccp4Map('blob.ccp4') });
    await q.settle();
    if (!r.ok) throw new Error(r.message);
    return (r.value as { made: { kind: string; ref: string }[] }).made.find((m) => m.kind === 'volume')!.ref;
  };

  it('is refused while its transform command is not composed, and taken when it is', async () => {
    const without = await compose({
      ...Volume,
      commands: (c) => Volume.commands!(c).filter((d) => d.id !== 'volume.transform'),
    });
    const ref = await load(without);
    const refused = await without.commands.run('move.start', { ref });
    expect(refused).toMatchObject({ ok: false, detail: { code: 'struct.move.not-movable' } });
    expect(without.models.move.active.value).toBeUndefined();
    await without.dispose();

    const q = await compose(Volume);
    const ok = await q.commands.run('move.start', { ref: await load(q) });
    expect(ok.ok).toBe(true);
    expect(q.models.move.active.value).toMatchObject({ kind: 'volume', transform: 'volume.transform' });
    await q.dispose();
  });
});

// a density streamed for a structure sits under it in the tree (the engine's streaming behavior makes it there): the
// probe puts a loaded volume under a structure the same way
const UnderStructure = PluginStateTransform.BuiltIn({
  name: 'move-test-volume-under-structure',
  display: { name: 'Volume under a structure' },
  from: SO.Molecule.Structure,
  to: SO.Volume.Data,
  params: { volume: PD.Value<unknown>(undefined) },
})({
  apply: ({ params }) => new SO.Volume.Data(params.volume as never, { label: 'Streamed' }),
});
const Probe: StructFeature = { id: 'move-test-probe', title: 'Probe', session: { transformers: [UnderStructure] } };

describe('a streamed volume (F-MOVE-1)', () => {
  it('volume.transform and move.* refuse a volume under a structure, naming it; one loaded on its own moves', async () => {
    const q = await sceneTestPlugin({ features: [...sceneFeatures(), Volume, Shape, Tools, Move, Probe] });
    const s = await load1cbs(q.engine);
    const r = await q.plugin.api.data.loadVolume({ file: ccp4Map('blob.ccp4') });
    await q.settle();
    if (!r.ok) throw new Error(r.message);
    const own = (r.value as { made: { kind: string; ref: string }[] }).made.find((m) => m.kind === 'volume')!.ref;
    const data = q.engine.state.data.cells.get(own)!.obj!.data;
    const under = q.engine.build().to(s.structure).apply(UnderStructure, { volume: data });
    await under.commit();
    await q.settle();
    const identity = [1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1];
    const shifted = identity.map((x, i) => (i === 12 ? 5 : x));
    const refused = await q.plugin.commands.run('volume.transform', { ref: under.ref, matrix: shifted });
    expect(refused).toMatchObject({ ok: false, detail: { code: 'struct.volume.streamed' } });
    expect(refused.message).toContain('move the structure');
    expect(await q.plugin.commands.run('move.start', { ref: under.ref })).toMatchObject({
      ok: false,
      detail: { code: 'struct.move.not-movable' },
    });
    expect((await q.plugin.commands.run('volume.transform', { ref: own, matrix: shifted })).ok).toBe(true);
    await q.dispose();
  });
});
