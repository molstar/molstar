/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The move handles (plugin › Tools › Move, Handles), headless: what a drag on a handle makes of a placement (the gizmo
// library's gestures on its pose), the binding's preview on the model's own representations and a release as one
// `move.set` (one step), a change under a drag cancelling it, and the move tool that shows them and claims the clicks.

import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import type { Representation } from '@molstar/graphics/repr/representation';
import type { DragFrame } from '@molstar/graphics/util/gizmo/gestures';
import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import {
  clearScene,
  load1cbs,
  type SceneTestPlugin,
  sceneFeatures,
  sceneTestPlugin,
} from '../../../models/_test/scene-fixture.js';
import { BoxShape3D } from '@molstar/plugin/state/transforms/shape/box';
import { ShapeRepresentation3D } from '@molstar/plugin/state/transforms/shape/representation';
import { Shape } from '../../shape/index.js';
import { Tools } from '../../tools/index.js';
import { applyToPlacement, HandleScreenSize, handlesFrame, MoveBinding } from '../handles.js';
import { Move, type MovePlacement } from '../index.js';
import type { Placement } from '../pose.js';

const frame: DragFrame = { right: Vec3.create(1, 0, 0), up: Vec3.create(0, 1, 0), perPixel: 0.5 };
const close = (a: ArrayLike<number>, b: readonly number[]) => b.forEach((x, i) => expect(a[i]).toBeCloseTo(x, 5));
const at = (m: Mat4, v: readonly number[]) => Vec3.transformMat4(Vec3(), Vec3.create(v[0], v[1], v[2]), m);

describe('a drag on a handle', () => {
  const from: Placement = { matrix: Mat4.identity(), center: Vec3.create(10, 0, 0) };

  it('the center moves in the screen’s plane', () => {
    const next = applyToPlacement(from, { kind: 'move' }, frame, 20, 0);
    close(at(next.matrix, [10, 0, 0]), [20, 0, 0]);
  });

  it('a ring turns about the center, which stays', () => {
    const next = applyToPlacement(from, { kind: 'roll' }, { ...frame, grab: [30, 0] } as DragFrame, 0, 20);
    close(at(next.matrix, [10, 0, 0]), [10, 0, 0]);
    expect(Mat4.areEqual(next.matrix, from.matrix, 1e-6)).toBe(false);
  });

  it('a scale given as v5’s matrix is kept under a move', () => {
    const scaled: Placement = { matrix: Mat4.fromScaling(Mat4(), Vec3.create(2, 2, 2)), center: Vec3.create(1, 0, 0) };
    const next = applyToPlacement(scaled, { kind: 'move' }, frame, 10, 0);
    // a unit along x from the center is still two units long
    const a = at(next.matrix, [1, 0, 0]);
    const b = at(next.matrix, [2, 0, 0]);
    expect(Vec3.distance(a, b)).toBeCloseTo(2, 6);
  });

  it('the handles are drawn at the center as placed, a fixed size on screen', () => {
    const moved: Placement = {
      matrix: Mat4.fromTranslation(Mat4(), Vec3.create(0, 5, 0)),
      center: Vec3.create(1, 2, 3),
    };
    close(Mat4.getTranslation(Vec3(), handlesFrame(moved)), [1, 7, 3]);
    expect(HandleScreenSize).toBe(90);
  });
});

describe('the binding and the move tool (plugin › Tools › Move, Handles)', () => {
  let p: SceneTestPlugin;
  let one: Awaited<ReturnType<typeof load1cbs>>;
  beforeAll(async () => {
    p = await sceneTestPlugin({ features: [...sceneFeatures(), Shape, Tools, Move] });
  });
  afterAll(() => p.dispose());
  beforeEach(async () => {
    one = await load1cbs(p.engine);
    await p.settle();
  });
  afterEach(async () => {
    await p.run('tool.clear');
    await clearScene(p.engine);
  });

  const placement = async (): Promise<Placement> => {
    const r = (await p.run<MovePlacement>('move.pose', { ref: one.structure })).data!;
    return { matrix: Mat4.fromArray(Mat4(), r.matrix as number[], 0), center: Vec3.create(...r.center) };
  };
  const cartoon = () => (p.engine.state.data.cells.get(one.cartoon)!.obj!.data as { repr: Representation.Any }).repr;

  it('a drag (begin, previews, release) is one step: the preview on its representations, the release one move.set', async () => {
    const binding = new MoveBinding(p.engine, p.models.move.commit);
    binding.show([{ key: one.structure, value: await placement(), label: '1CBS', kind: 'structure' }]);
    const from = await placement();
    const steps = p.models.history.steps.value.length;
    binding.begin(one.structure);
    let next = from;
    for (const dx of [4, 8, 12]) {
      next = binding.apply(from, { kind: 'move' }, frame, dx, 0);
      await binding.preview(one.structure, from, next);
    }
    // the preview: the representation's transient transform, the state untouched
    expect(Mat4.isIdentity(cartoon().state.previewTransform)).toBe(false);
    expect(Mat4.isIdentity((await placement()).matrix)).toBe(true);
    expect(await binding.commit(one.structure, from, next)).toBe(true);
    await p.settle();
    expect(Mat4.isIdentity(cartoon().state.previewTransform)).toBe(true);
    expect(Mat4.areEqual((await placement()).matrix, next.matrix, 1e-6)).toBe(true);
    expect(p.models.history.steps.value.length).toBe(steps + 1);
    await p.run('history.undo');
    expect(Mat4.isIdentity((await placement()).matrix)).toBe(true);
    binding.dispose();
  });

  it('a change under a drag (another move) cancels it; a cancel puts the preview back', async () => {
    const binding = new MoveBinding(p.engine, p.models.move.commit);
    const keys: string[] = [];
    binding.invalidated.subscribe((k: string) => keys.push(k));
    const from = await placement();
    binding.begin(one.structure);
    await binding.preview(one.structure, from, binding.apply(from, { kind: 'move' }, frame, 6, 0));
    await p.run('move.nudge', { ref: one.structure, by: [0, 1, 0] });
    binding.changed();
    expect(keys).toEqual([one.structure]);
    binding.cancel();
    expect(Mat4.isIdentity(cartoon().state.previewTransform)).toBe(true);
    binding.dispose();
  });

  it('a cell removed under a drag, the last in the tree too, cancels it', async () => {
    const binding = new MoveBinding(p.engine, p.models.move.commit);
    const keys: string[] = [];
    binding.invalidated.subscribe((k: string) => keys.push(k));
    binding.begin(one.structure);
    // the last cell in the model's walk (a leaf): its removal leaves every earlier cell's params as they were
    const state = p.engine.state.data;
    let last = one.structure;
    for (let kids = state.tree.children.get(last); kids?.size; kids = state.tree.children.get(last)) {
      last = [...kids.values()].at(-1)!;
    }
    expect(last).not.toBe(one.structure);
    await p.engine.build().delete(last).commit();
    binding.changed();
    expect(keys).toEqual([one.structure]);
    binding.cancel();
    binding.dispose();
  });

  it('a shape’s sibling representation (the same provider) is previewed and moves on the commit', async () => {
    const provider = p.engine.build().toRoot().apply(BoxShape3D, {});
    const a = provider.apply(ShapeRepresentation3D, {});
    const b = provider.apply(ShapeRepresentation3D, {});
    await provider.commit();
    await p.settle();
    const reprOf = (ref: string) =>
      (p.engine.state.data.cells.get(ref)!.obj!.data as { repr: Representation.Any }).repr;
    const pose = async (ref: string) => (await p.run<MovePlacement>('move.pose', { ref })).data!;
    const r = await pose(a.ref);
    const from: Placement = {
      matrix: Mat4.fromArray(Mat4(), r.matrix as number[], 0),
      center: Vec3.create(...r.center),
    };
    const binding = new MoveBinding(p.engine, p.models.move.commit);
    binding.show([{ key: a.ref, value: from, label: 'box', kind: 'shape' }]);
    binding.begin(a.ref);
    const next = binding.apply(from, { kind: 'move' }, frame, 8, 0);
    await binding.preview(a.ref, from, next);
    expect(Mat4.isIdentity(reprOf(a.ref).state.previewTransform)).toBe(false);
    expect(Mat4.isIdentity(reprOf(b.ref).state.previewTransform)).toBe(false);
    expect(await binding.commit(a.ref, from, next)).toBe(true);
    await p.settle();
    expect(Mat4.isIdentity(reprOf(b.ref).state.previewTransform)).toBe(true);
    const moved = await pose(b.ref);
    expect(Mat4.areEqual(Mat4.fromArray(Mat4(), moved.matrix as number[], 0), next.matrix, 1e-6)).toBe(true);
    binding.dispose();
  });

  it('the move tool shows the handles while on (its chip names it); Esc cancels a drag first, then ends it', async () => {
    await p.run('tool.set', { tool: 'move', args: { ref: one.structure } });
    expect(p.models.tool.value).toMatchObject({ id: 'move', title: 'Move' });
    expect(p.models.move.active.value).toMatchObject({ ref: one.structure, kind: 'structure' });
    // its canvas clicks are its own: a pick does nothing
    expect((await p.run('tool.pick', { target: 'ligand' })).changed).toBeFalsy();
    expect(p.models.move.active.value?.ref).toBe(one.structure);
    p.models.move.dragging.set(true);
    await p.run('tool.escape');
    expect(p.models.move.dragging.value).toBe(false);
    expect(p.models.tool.value?.id).toBe('move');
    await p.run('tool.escape');
    expect(p.models.tool.value).toBeUndefined();
    expect(p.models.move.active.value).toBeUndefined();
  });

  it('the model removed takes the handles and the tool with it', async () => {
    await p.run('tool.set', { tool: 'move', args: { ref: one.structure } });
    await p.run('structure.remove', { structure: one.structure });
    await p.settle();
    expect(p.models.move.active.value).toBeUndefined();
    expect(p.models.tool.value).toBeUndefined();
  });
});
