/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The move area (plugin › Tools › Move): what can be moved and where (`move.list`, `move.pose`), placed by a pose or
// v5's matrix (`move.set`), nudged, reset; each write the model's own transform command, one step; headless.

import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { BoxShape3D } from '@molstar/plugin/state/transforms/shape/box';
import { ShapeRepresentation3D } from '@molstar/plugin/state/transforms/shape/representation';
import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import {
  clearScene,
  load1cbs,
  type SceneTestPlugin,
  sceneFeatures,
  sceneTestPlugin,
} from '../../../models/_test/scene-fixture.js';
import type { StructPluginInternals } from '../../../plugin.js';
import { testStructPlugin } from '../../../testing.js';
import { sessionFeatures, sessionTestPlugin } from '../../../session/_test/fixture.js';
import type { SavedFile } from '../../../session/types.js';
import { Shape } from '../../shape/index.js';
import { Tools } from '../../tools/index.js';
import { Volume } from '../../volume/index.js';
import { ccp4Map } from '../../volume/_test/fixtures.js';
import { streamedFor } from '../../volume/streamed.js';
import { Move, type MoveInfo, type MovePlacement } from '../index.js';

let p: SceneTestPlugin;
let one: Awaited<ReturnType<typeof load1cbs>>;
beforeAll(async () => {
  p = await sceneTestPlugin({ features: [...sceneFeatures(), Shape, Tools, Move] });
});
afterAll(async () => {
  await p.dispose();
});
beforeEach(async () => {
  one = await load1cbs(p.engine);
  await p.settle();
});
afterEach(() => clearScene(p.engine));

const steps = () => p.models.history.steps.value.length;
const pose = async (ref = one.structure) => (await p.run<MovePlacement>('move.pose', { ref })).data!;
const close = (a: readonly number[], b: readonly number[], digits = 3) =>
  b.forEach((x, i) => expect(a[i]).toBeCloseTo(x, digits));

describe('where a model is (move.list, move.pose)', () => {
  it('a structure as loaded: its center where it was, no turn', async () => {
    const list = (await p.run<readonly MoveInfo[]>('move.list')).data!;
    // the structure, then its components (each moves apart from it)
    expect(list.map((m) => [m.ref, m.kind])).toEqual([
      [one.structure, 'structure'],
      [one.polymer, 'component'],
    ]);
    expect(list[1].label).toMatch(/ of /);
    const now = await pose();
    close(now.position, now.center);
    expect(now.rotation).toEqual({ axis: [0, 0, 1], angle: 0 });
    expect(Mat4.isIdentity(Mat4.fromArray(Mat4(), now.matrix as number[], 0))).toBe(true);
  });
});

describe('a component moved apart (v5’s transform on any structure node; plugin › Tools › Move)', () => {
  const identity = (m: MovePlacement) => Mat4.isIdentity(Mat4.fromArray(Mat4(), m.matrix as number[], 0));

  it('a ligand’s atoms move their component, not the structure: one step, the polymer stays, undone', async () => {
    const ligand = (await p.run<{ ref: string }>('component.add', { target: 'ligand', label: 'Ligand' })).data!.ref;
    await p.settle();
    // the closest movable node holding the target: the smallest component holding every atom
    const closest = (target: unknown) => p.run<MoveInfo | null>('move.closest', { target });
    expect((await closest('ligand')).data).toMatchObject({ ref: ligand, kind: 'component', label: /^Ligand of / });
    expect((await closest('polymer')).data?.ref).toBe(one.polymer);
    // atoms of both: no component holds them, the structure
    expect(
      (await closest({ select: { combine: 'union', of: [{ keyword: 'ligand' }, { keyword: 'polymer' }] } })).data?.ref,
    ).toBe(one.structure);
    const { center } = await pose(ligand);
    const before = steps();
    const to = [center[0] + 10, center[1], center[2]];
    expect((await p.run('move.set', { ref: ligand, position: to })).changed).toBe(true);
    expect(steps()).toBe(before + 1);
    close((await pose(ligand)).position, to);
    expect(identity(await pose())).toBe(true);
    expect(identity(await pose(one.polymer))).toBe(true);
    // a representation added to the moved component goes under its transform (it moves with it)
    await p.run('representation.set', { target: 'ligand', type: 'ball-and-stick' });
    const state = p.engine.state.data;
    const decorator = [...(state.tree.children.get(ligand)?.values() ?? [])].find(
      (c) => state.cells.get(c)?.transform.transformer.definition.isDecorator,
    );
    expect(decorator).toBeDefined();
    expect(state.tree.children.get(decorator!)?.size).toBeGreaterThan(0);
    await p.run('history.undo');
    await p.run('history.undo');
    close((await pose(ligand)).position, center);
    // reset: as loaded
    await p.run('move.set', { ref: ligand, position: to });
    await p.run('move.reset', { ref: ligand });
    expect(identity(await pose(ligand))).toBe(true);
  });
});

describe('move.set (a pose or v5’s matrix)', () => {
  it('a position: the center goes there, one step, undone', async () => {
    const { center } = await pose();
    const before = steps();
    const to = [center[0] + 10, center[1], center[2] - 5];
    expect((await p.run('move.set', { ref: one.structure, position: to })).changed).toBe(true);
    expect(steps()).toBe(before + 1);
    close((await pose()).position, to);
    expect((await p.run('move.set', { ref: one.structure, position: to })).changed).toBe(false);
    await p.run('history.undo');
    close((await pose()).position, center);
    // redo puts the move back, the same step
    await p.run('history.redo');
    close((await pose()).position, to);
    expect(steps()).toBe(before + 1);
  });

  it('a turn (axis, degrees): about the center, which stays', async () => {
    const { center } = await pose();
    await p.run('move.set', { ref: one.structure, rotation: { axis: [0, 0, 2], angle: 90 } });
    const now = await pose();
    close(now.position, center);
    close(now.rotation.axis, [0, 0, 1]);
    expect(now.rotation.angle).toBeCloseTo(90, 3);
  });

  it('v5’s matrix: written as given', async () => {
    const m = Mat4.fromTranslation(Mat4(), Vec3.create(3, 4, 5));
    await p.run('move.set', { ref: one.structure, matrix: Array.from(m) });
    close((await pose()).matrix, Array.from(m), 6);
  });

  it('a gesture’s runs (a drag of a number) are one step', async () => {
    const { center } = await pose();
    const before = steps();
    for (const dx of [1, 2, 3]) {
      await p.plugin.commands.run(
        'move.set',
        { ref: one.structure, position: [center[0] + dx, center[1], center[2]] },
        { gesture: 'g-1' },
      );
    }
    await p.run('move.reset', { ref: one.structure });
    expect(steps()).toBe(before + 2);
  });

  it('numbers that are not a pose: refused before anything runs, naming the field', async () => {
    const cases: [object, string][] = [
      [{ position: [1, Number.NaN, 0] }, 'position'],
      [{ rotation: { axis: [0, 0, 0], angle: 10 } }, 'rotation.axis'],
      [{ rotation: { axis: [0, 0, 1], angle: 'x' } }, 'rotation.angle'],
      [{ matrix: [1, 2, 3] }, 'matrix'],
      [{ matrix: Array.from(Mat4.identity()), position: [0, 0, 0] }, 'matrix'],
    ];
    for (const [args, field] of cases) {
      const r = await p.plugin.commands.run('move.set', { ref: one.structure, ...args } as never);
      expect(r).toMatchObject({ ok: false, code: 'invalid', field });
      expect(r.detail?.code).toBe('struct.move.bad-pose');
    }
  });
});

describe('move.nudge and move.reset', () => {
  it('a nudge moves by and turns about the center as placed now; reset puts it back, one step', async () => {
    const { center } = await pose();
    await p.run('move.nudge', { ref: one.structure, by: [1, 0, 0] });
    await p.run('move.nudge', { ref: one.structure, by: [1, 0, 0], turn: { axis: [0, 1, 0], angle: 30 } });
    await p.run('move.nudge', { ref: one.structure, turn: { axis: [0, 1, 0], angle: 30 } });
    const now = await pose();
    close(now.position, [center[0] + 2, center[1], center[2]]);
    expect(now.rotation.angle).toBeCloseTo(60, 3);
    const before = steps();
    expect((await p.run('move.reset', { ref: one.structure })).changed).toBe(true);
    expect(steps()).toBe(before + 1);
    expect(Mat4.isIdentity(Mat4.fromArray(Mat4(), (await pose()).matrix as number[], 0))).toBe(true);
    expect((await p.run('move.reset', { ref: one.structure })).changed).toBe(false);
  });

  it('a shape loaded on its own is moved by its pose too', async () => {
    const provider = p.engine.build().toRoot().apply(BoxShape3D, {});
    const repr = provider.apply(ShapeRepresentation3D, {});
    await provider.commit();
    await p.settle();
    const list = (await p.run<readonly MoveInfo[]>('move.list')).data!;
    expect(list.map((m) => m.kind)).toEqual(['structure', 'component', 'shape']);
    const { center } = await pose(repr.ref);
    await p.run('move.nudge', { ref: repr.ref, by: [0, 2, 0] });
    close((await pose(repr.ref)).position, [center[0], center[1] + 2, center[2]]);
    close((await pose(repr.ref)).center, center);
  });
});

describe('a session saved after a move (plugin › Session)', () => {
  it('opened again, the pose is where it was left', async () => {
    const { center } = await pose();
    const to = [center[0] + 7, center[1] - 3, center[2]];
    await p.run('move.set', { ref: one.structure, position: to, rotation: { axis: [0, 1, 0], angle: 40 } });
    const turned = (await pose()).rotation;
    const saved = await p.run<SavedFile>('session.save', { form: 'archive' });
    const q = await sessionTestPlugin({ features: sessionFeatures([...sceneFeatures(), Shape, Tools, Move]) });
    await q.run('session.open', { file: { name: saved.data!.name, bytes: saved.data!.bytes }, confirm: true });
    await q.settle();
    const list = (await q.run<readonly MoveInfo[]>('move.list')).data!;
    expect(list.map((m) => m.kind)).toEqual(['structure', 'component']);
    const back = (await q.run<MovePlacement>('move.pose', { ref: list[0].ref })).data!;
    close(back.position, to);
    close(back.rotation.axis, turned.axis);
    expect(back.rotation.angle).toBeCloseTo(turned.angle, 3);
    await q.dispose();
  });
});

describe('volumes', () => {
  it('a volume loaded on its own: placed, reset (the identity through volume.transform)', async () => {
    const q = (await testStructPlugin({ features: [Volume, Shape, Tools, Move] })) as StructPluginInternals;
    const r = await q.api.data.loadVolume({ file: ccp4Map('blob.ccp4') });
    await q.settle();
    const ref = (r.value as { made: { kind: string; ref: string }[] }).made.find((m) => m.kind === 'volume')!.ref;
    const at = (await q.commands.run('move.pose', { ref })).value as MovePlacement;
    await q.commands.run('move.nudge', { ref, by: [5, 0, 0] });
    close(((await q.commands.run('move.pose', { ref })).value as MovePlacement).position, [
      at.position[0] + 5,
      at.position[1],
      at.position[2],
    ]);
    expect((await q.commands.run('move.reset', { ref })).ok).toBe(true);
    close(((await q.commands.run('move.pose', { ref })).value as MovePlacement).position, at.position);
    await q.dispose();
  });

  it('a volume streamed for a structure moves with it: its structure named', () => {
    const cell = (ref: string, parent: string, transformer: string, type?: string) => ({
      transform: { ref, parent, transformer: { id: transformer } },
      obj: type ? { type: { name: type } } : undefined,
    });
    const cells = new Map([
      ['root', cell('root', 'root', 'root')],
      ['s', cell('s', 'root', 'ms-plugin.structure-from-model', 'Structure')],
      ['info', cell('info', 's', 'ms-plugin.create-volume-streaming-info')],
      ['behavior', cell('behavior', 'info', 'ms-plugin.create-volume-streaming-behavior')],
      ['v', cell('v', 'behavior', 'ms-plugin.create-volume-streaming-visual', 'Volume')],
      ['own', cell('own', 'root', 'ms-plugin.volume-from-ccp4', 'Volume')],
    ]);
    const engine = { state: { data: { cells, tree: { root: { ref: 'root' } } } } } as never;
    expect(streamedFor(engine, 'v')).toBe('s');
    expect(streamedFor(engine, 'own')).toBeUndefined();
    // moved: its conformation transform (a decorator, a Structure too) under it, the stream under that: still 's'
    const decorated = new Map([
      ...cells,
      [
        't',
        {
          transform: {
            ref: 't',
            parent: 's',
            transformer: { id: 'ms-plugin.transform-structure-conformation', definition: { isDecorator: true } },
          },
          obj: { type: { name: 'Structure' } },
        },
      ],
      ['info', cell('info', 't', 'ms-plugin.create-volume-streaming-info')],
    ] as never);
    expect(streamedFor({ state: { data: { cells: decorated, tree: { root: { ref: 'root' } } } } } as never, 'v')).toBe(
      's',
    );
  });
});
