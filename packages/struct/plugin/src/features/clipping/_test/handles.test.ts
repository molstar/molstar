/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Sphere3D } from '@molstar/core/math/geometry';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import type { DragFrame } from '@molstar/graphics/util/gizmo/gestures';
import { RepresentationClip } from '@molstar/plugin/state/helpers/representation-clip';
import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import {
  clearScene,
  load1cbs,
  type SceneTestPlugin,
  sceneFeatures,
  sceneTestPlugin,
} from '../../../models/_test/scene-fixture.js';
import { QueryLanguages } from '../../../selection/languages.js';
import { Selection } from '../../selection/index.js';
import { Tools } from '../../tools/index.js';
import { type CutObject, coneAngle, coneScale } from '../cuts.js';
import { applyToCut, ClipBinding, dragParams } from '../handles.js';
import { ConeAngleHandle, gizmoGeometry } from '../handles-geometry.js';
import { Clipping } from '../index.js';
import type { StructFeature } from '../../../spec.js';

// The active cut's handles (plugin › Tools › Clipping, Handles), headless: what a drag on a handle makes of the cut
// (the gizmo library's gestures on its pose; the cone's angle the binding's own), a release as one `clipping.update`
// (one step), the handles' layout per shape, and the clip tool that shows them and claims the canvas's clicks.

const frame: DragFrame = { right: Vec3.create(1, 0, 0), up: Vec3.create(0, 1, 0), perPixel: 0.5 };
const close = (a: ArrayLike<number>, b: readonly number[]) => b.forEach((x, i) => expect(a[i]).toBeCloseTo(x, 6));
const cut = (
  type: CutObject['type'],
  scale = Vec3.create(10, 10, 10),
  rotation = { axis: Vec3.create(1, 0, 0), angle: 0 },
): CutObject => ({
  type,
  invert: false,
  position: Vec3.create(0, 0, 0),
  rotation,
  scale,
  transform: undefined as never,
  tag: 'clip-t',
});

describe('a drag on a handle', () => {
  it('moves a cut and leaves its rotation as it was; the release is only what moved', () => {
    const turned = cut('cube', undefined, { axis: Vec3.create(0, 0, 3), angle: -30 });
    const next = applyToCut(turned, { kind: 'move' }, frame, 20, 0);
    close(next.position, [10, 0, 0]);
    expect(next.rotation).toBe(turned.rotation);
    expect(dragParams(turned, next)).toEqual({ position: [10, 0, 0] });
  });

  it("drags a turned box's face along its own axis: the opposite face stays", () => {
    const turned = cut('cube', undefined, { axis: Vec3.create(0, 0, 1), angle: 90 });
    const next = applyToCut(turned, { kind: 'faces', faces: [{ axis: 0, sign: 1 }] }, frame, 0, -8);
    expect(next.scale[0]).toBeCloseTo(14, 6);
    close(next.position, [0, 2, 0]);
    expect(Object.keys(dragParams(turned, next)).sort()).toEqual(['position', 'scale']);
  });

  it('turns a cut: the release is its rotation', () => {
    const from = cut('cube', undefined, { axis: Vec3.create(0, 0, 2), angle: 30 });
    const next = applyToCut(from, { kind: 'turn' }, frame, 10, 0);
    expect(dragParams(from, next).rotation).toBeDefined();
  });

  it("widens a cylinder by its rim (x and z, its height kept) and a cone by its rim (the angle's tangent)", () => {
    const cylinder = applyToCut(
      cut('cylinder', Vec3.create(10, 20, 10)),
      { kind: 'scale', axes: [0, 2] },
      { ...frame, grab: [20, 0] },
      10,
      0,
    );
    close(cylinder.scale, [15, 20, 15]);
    const cone = applyToCut(
      cut('infiniteCone', coneScale(30)),
      { kind: 'custom', id: ConeAngleHandle },
      { ...frame, grab: [20, 0] },
      20,
      0,
    );
    expect(Math.tan((coneAngle(cone.scale) * Math.PI) / 180)).toBeCloseTo(2 * Math.tan(Math.PI / 6), 6);
  });

  it('never sizes a plane', () => {
    const plane = cut('plane');
    expect(applyToCut(plane, { kind: 'scale' }, { ...frame, grab: [20, 0] }, 20, 0)).toBe(plane);
  });
});

describe('the handles’ layout', () => {
  const bounds = Sphere3D.create(Vec3(), 20);
  it('a plane: its move and turn handles alone; a box, an ellipsoid, a cylinder their sizing handles too', () => {
    const plane = gizmoGeometry(cut('plane'), bounds);
    expect(plane.handleLines).toBeUndefined();
    expect(plane.handlePoints).toBeUndefined();
    for (const type of ['cube', 'sphere', 'cylinder'] as const) {
      const g = gizmoGeometry(cut(type), bounds);
      expect(g.handlePoints?.pointCount).toBeGreaterThan(0);
      expect(g.groups.some((h) => h.handle.kind === 'faces')).toBe(true);
      expect(g.moveParts.every((p) => p.screenSize === 90)).toBe(true);
    }
    const cone = gizmoGeometry(cut('infiniteCone', coneScale(25)), bounds);
    expect(cone.groups.some((h) => h.handle.kind === 'custom' && h.handle.id === ConeAngleHandle)).toBe(true);
  });
});

/** Another tool (a host's): turning it on ends the clip tool. */
const OtherTool: StructFeature = {
  id: 'other-tool',
  title: 'Another tool',
  tools: [{ id: 'other', title: 'Other', hint: () => 'Another tool', pick: () => undefined }],
};

describe('the clip tool and a release (plugin › Tools › Clipping, Handles)', () => {
  let p: SceneTestPlugin;
  let one: Awaited<ReturnType<typeof load1cbs>>;
  beforeAll(async () => {
    p = await sceneTestPlugin({
      features: [...sceneFeatures(), QueryLanguages, Selection, Tools, Clipping, OtherTool],
    });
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

  it('the clip tool shows the cut’s handles while on; its chip names it; Esc or Done hides them', async () => {
    const ref = (await p.run<{ ref: string }>('clipping.add', { target: 'polymer', params: { shape: 'cube' } })).data!
      .ref;
    await p.run('tool.set', { tool: 'clip', args: { ref } });
    expect(p.models.tool.value).toMatchObject({ id: 'clip', title: 'Clip' });
    expect(p.models.clipping.active.value).toBe(ref);
    await p.run('tool.clear');
    expect(p.models.clipping.active.value).toBeUndefined();
    await expect(p.run('clipping.handles', { ref: 'clip-nope' })).rejects.toMatchObject({
      code: 'struct.clipping.not-found',
    });
  });

  it('the tool’s own ends (Done, Escape, another tool) hide the handles and leave the cut applied, unchanged', async () => {
    const ref = (await p.run<{ ref: string }>('clipping.add', { target: 'polymer', params: { shape: 'sphere' } })).data!
      .ref;
    const before = RepresentationClip.get(p.engine.state.data.cells.get(one.cartoon)!.transform.params)!.objects;
    for (const end of [
      () => p.run('tool.clear'),
      () => p.run('tool.escape'),
      () => p.run('tool.set', { tool: 'other' }),
    ]) {
      await p.run('tool.set', { tool: 'clip', args: { ref } });
      expect(p.models.clipping.active.value).toBe(ref);
      await end();
      expect(p.models.clipping.active.value).toBeUndefined();
      expect(p.models.tool.value?.id).not.toBe('clip');
      // the cut itself: still on its representation, unchanged
      const now = RepresentationClip.get(p.engine.state.data.cells.get(one.cartoon)!.transform.params)!.objects;
      expect(now).toEqual(before);
      await p.run('tool.clear');
    }
  });

  const objectOf = () =>
    RepresentationClip.get(p.engine.state.data.cells.get(one.cartoon)!.transform.params)!.objects[0];

  it('a drag through the binding (begin, previews, release) is one step: the feature’s commit, one undo back', async () => {
    const ref = (await p.run<{ ref: string }>('clipping.add', { target: 'polymer', params: { shape: 'cube' } })).data!
      .ref;
    const object = objectOf();
    // the handles' binding with the feature's own commit (what the controller calls on release)
    const binding = new ClipBinding(p.engine, p.models.clipping.commit);
    const steps = p.models.history.steps.value.length;
    binding.begin(ref, object);
    let next = object;
    for (const dx of [4, 12, 20]) {
      next = binding.apply(object, { kind: 'move' }, frame, dx, 0);
      await binding.preview(ref, object, next);
    }
    // previews are outside the state: no step yet
    expect(p.models.history.steps.value.length).toBe(steps);
    expect(await binding.commit(ref, object, next)).toBe(true);
    expect(objectOf().position[0]).toBeCloseTo(object.position[0] + 10, 6);
    expect(objectOf().tag).toBe(ref);
    expect(p.models.history.steps.value.length).toBe(steps + 1);
    await p.run('history.undo');
    expect(objectOf().position[0]).toBeCloseTo(object.position[0], 6);
    binding.dispose();
  });

  it('a cone’s rim dragged is committed (its angle), never lost as Unchanged', async () => {
    const ref = (
      await p.run<{ ref: string }>('clipping.add', { target: 'polymer', params: { shape: 'infiniteCone', angle: 30 } })
    ).data!.ref;
    const object = objectOf();
    const binding = new ClipBinding(p.engine, p.models.clipping.commit);
    binding.begin(ref, object);
    const next = binding.apply(object, { kind: 'custom', id: ConeAngleHandle }, { ...frame, grab: [20, 0] }, 20, 0);
    expect(await binding.commit(ref, object, next)).toBe(true);
    expect((await p.run<readonly { angle?: number }[]>('clipping.list')).data![0].angle).toBeCloseTo(
      (Math.atan(2 * Math.tan(Math.PI / 6)) * 180) / Math.PI,
      4,
    );
    // a release that changes nothing is not taken (the controller puts the cut back)
    binding.begin(ref, objectOf());
    expect(await binding.commit(ref, objectOf(), objectOf())).toBe(false);
    binding.dispose();
  });

  it('a change under a drag (another edit, an undo) invalidates it', async () => {
    const ref = (await p.run<{ ref: string }>('clipping.add', { target: 'polymer', params: { shape: 'cube' } })).data!
      .ref;
    const binding = new ClipBinding(p.engine, p.models.clipping.commit);
    const told: string[] = [];
    const sub = binding.invalidated.subscribe((k) => told.push(k));
    binding.begin(ref, objectOf());
    binding.changed();
    expect(told).toEqual([]);
    await p.run('clipping.update', { ref, params: { invert: true } });
    binding.changed();
    expect(told).toEqual([ref]);
    sub.unsubscribe();
    binding.dispose();
  });

  it('the clip tool ends with its cut (an undo); a redo leaves it off; a start that fails leaves no tool', async () => {
    const ref = (await p.run<{ ref: string }>('clipping.add', { target: 'polymer', params: { shape: 'cube' } })).data!
      .ref;
    await p.run('tool.set', { tool: 'clip', args: { ref } });
    await p.run('history.undo');
    await p.settle();
    expect(p.models.tool.value).toBeUndefined();
    expect(p.models.clipping.active.value).toBeUndefined();
    await p.run('history.redo');
    await p.settle();
    expect((await p.run<readonly unknown[]>('clipping.list')).data).toHaveLength(1);
    expect(p.models.tool.value).toBeUndefined();
    await expect(p.run('tool.set', { tool: 'clip', args: { ref: 'clip-gone' } })).rejects.toMatchObject({
      code: 'struct.clipping.not-found',
    });
    expect(p.models.tool.value).toBeUndefined();
  });

  it('Escape during a drag cancels the drag only; a second ends the tool', async () => {
    const ref = (await p.run<{ ref: string }>('clipping.add', { target: 'polymer', params: { shape: 'cube' } })).data!
      .ref;
    await p.run('tool.set', { tool: 'clip', args: { ref } });
    // a drag on (the handles say so: headless, the model's state)
    (p.models.clipping.dragging as unknown as { set(v: boolean): void }).set(true);
    expect((await p.run('tool.escape')).message).toBe('Clip: cancelled');
    expect(p.models.clipping.dragging.value).toBe(false);
    expect(p.models.tool.value?.id).toBe('clip');
    await p.run('tool.escape');
    expect(p.models.tool.value).toBeUndefined();
  });
});
