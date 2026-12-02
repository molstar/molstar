/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import { Mat4 } from '@molstar/core/math/linear-algebra';
import { BoxShape3D } from '@molstar/plugin/state/transforms/shape/box';
import { ShapeRepresentation3D } from '@molstar/plugin/state/transforms/shape/representation';
import { checkConformance } from '../../../commands/conformance.js';
import { clearScene, load1cbs, type SceneTestPlugin, sceneTestPlugin } from '../../../models/_test/scene-fixture.js';
import { sceneFeatures } from '../../../models/_test/scene-fixture.js';
import { Shape, shapeMatrix } from '../index.js';

let p: SceneTestPlugin;
beforeAll(async () => {
  p = await sceneTestPlugin({ features: [...sceneFeatures(), Shape] });
});
afterAll(() => p.dispose());
afterEach(() => clearScene(p.engine));

/** A box shape the way a loaded mesh is: a provider and its representation. */
async function addBox() {
  const provider = p.engine.build().toRoot().apply(BoxShape3D, {});
  const repr = provider.apply(ShapeRepresentation3D, {});
  await provider.commit();
  await p.settle();
  return { provider: provider.ref, repr: repr.ref };
}

const params = (ref: string) => p.engine.state.data.cells.get(ref)!.transform.params as Record<string, unknown>;

describe('shapes (F-SHAPE-1)', () => {
  it('a loaded shape is a scene node; its eye, params and removal are commands', async () => {
    const box = await addBox();
    expect(p.models.scene.get(box.repr)).toMatchObject({ kind: 'shape', visible: true });
    expect((await p.run('shape.set-visibility', { ref: box.repr, visible: false })).changed).toBe(true);
    expect(p.models.scene.get(box.repr)!.visible).toBe(false);
    expect((await p.run('shape.set-visibility', { ref: box.repr, visible: false })).changed).toBe(false);

    const key = Object.keys(params(box.repr))[0];
    // a param that is not the representation's is refused, naming those it has
    await expect(p.run('shape.update', { ref: box.repr, params: { nonsense: 1 } })).rejects.toMatchObject({
      code: 'struct.shape.no-param',
    });
    const now = params(box.repr)[key];
    expect((await p.run('shape.update', { ref: box.repr, params: { [key]: now } })).changed).toBe(false);

    expect((await p.run('shape.remove', { ref: box.repr })).changed).toBe(true);
    // its provider goes with it: nothing else held it
    expect(p.engine.state.data.cells.has(box.provider)).toBe(false);
    expect(p.models.scene.get(box.repr)).toBeUndefined();
    await expect(p.run('shape.remove', { ref: box.repr })).rejects.toMatchObject({ code: 'struct.scene.not-found' });
  });

  it('two shapes that share a provider: removing one keeps the provider (and its move), the last takes it', async () => {
    const provider = p.engine.build().toRoot().apply(BoxShape3D, {});
    const a = provider.apply(ShapeRepresentation3D, {});
    const b = provider.apply(ShapeRepresentation3D, {});
    await provider.commit();
    await p.settle();
    await p.run('shape.transform', { ref: a.ref, matrix: Mat4.fromTranslation(Mat4(), [1, 0, 0]) });
    await p.run('shape.remove', { ref: a.ref });
    expect(p.engine.state.data.cells.has(provider.ref)).toBe(true);
    expect(p.engine.state.data.cells.has(b.ref)).toBe(true);
    expect(p.models.scene.get(b.ref)).toMatchObject({ kind: 'shape' });
    await p.run('shape.remove', { ref: b.ref });
    expect(p.engine.state.data.cells.has(provider.ref)).toBe(false);
  });

  it('a move writes the provider decorator once; the same matrix again and a reset say so', async () => {
    const box = await addBox();
    const m = Mat4.fromTranslation(Mat4(), [3, 0, 0]);
    expect((await p.run('shape.transform', { ref: box.repr, matrix: m })).changed).toBe(true);
    expect((await p.run('shape.transform', { ref: box.repr, matrix: m })).changed).toBe(false);
    expect(Mat4.areEqual(shapeMatrix(p.engine, box.repr), m, 0)).toBe(true);
    // the representation is still the same node, under the decorator
    expect(p.models.scene.get(box.repr)).toMatchObject({ kind: 'shape' });
    expect((await p.run('shape.reset-transform', { ref: box.repr })).changed).toBe(true);
    expect((await p.run('shape.reset-transform', { ref: box.repr })).changed).toBe(false);
  });

  it('the unit cell is a shape node: its eye and params work, a move is refused (it has no provider)', async () => {
    const one = await load1cbs(p.engine);
    await p.run('structure.show-unit-cell', { structure: one.structure, visible: true });
    const cell = p.models.scene.roots.value.find((n) => n.kind === 'shape');
    expect(cell?.label).toBe('Unit Cell');
    expect((await p.run('shape.set-visibility', { ref: cell!.id, visible: false })).changed).toBe(true);
    await expect(
      p.run('shape.transform', { ref: cell!.id, matrix: Mat4.fromTranslation(Mat4(), [1, 0, 0]) }),
    ).rejects.toMatchObject({ code: 'struct.shape.not-movable' });
    // removing it leaves the structure's model
    await p.run('shape.remove', { ref: cell!.id });
    expect(p.models.scene.get(one.structure)).toBeDefined();
  });

  it('a move dragged is one step', async () => {
    const box = await addBox();
    const before = p.models.history.steps.value.length;
    for (const x of [1, 2, 3]) {
      const r = await p.plugin.commands.run(
        'shape.transform',
        { ref: box.repr, matrix: Mat4.fromTranslation(Mat4(), [x, 0, 0]) },
        { gesture: 'drag-1' },
      );
      expect(r.ok).toBe(true);
    }
    await p.settle();
    expect(p.models.history.steps.value.length).toBe(before + 1);
  });

  it('conforms: params, results, effect, undo', async () => {
    const box = await addBox();
    const skipOthers = () =>
      Object.fromEntries(
        p.plugin.commands.commands.value.filter((c) => !c.id.startsWith('shape.')).map((c) => [c.id, 'not shape']),
      );
    const findings = await checkConformance(p.plugin, {
      cases: {
        'shape.set-visibility': { ref: box.repr, visible: false },
        'shape.update': { ref: box.repr, params: { alpha: 0.5 } },
        'shape.transform': { ref: box.repr, matrix: Mat4.fromTranslation(Mat4(), [1, 0, 0]) },
        'shape.reset-transform': { ref: box.repr },
        'shape.remove': { ref: box.repr },
      },
      skip: skipOthers(),
    });
    expect(findings).toEqual([]);
  });
});
