/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { ModelUnitcell3D } from '@molstar/engine/state/transforms/structure/unitcell';
import { Mat4 } from '@molstar/core/math/linear-algebra';
import { StructureFromTrajectory } from '@molstar/engine/state/transforms/structure/hierarchy';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import {
  clearScene,
  load1cbs,
  exampleCif,
  type SceneTestPlugin,
  sceneTestPlugin,
} from '../../../models/_test/scene-fixture.js';
import { countingProperty } from '../../../models/_test/property-fixture.js';
import { Task } from '@molstar/core/task';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CustomPropertyDescriptor } from '@molstar/model/model/custom-property';
import { CustomStructureProperty } from '@molstar/model/props/common/custom-structure-property';

let p: SceneTestPlugin;
let one: Awaited<ReturnType<typeof load1cbs>>;
beforeAll(async () => {
  p = await sceneTestPlugin();
});
afterAll(() => p.dispose());
// each test from one fresh load: the tests run shuffled too
beforeEach(async () => {
  one = await load1cbs(p.engine);
});
afterEach(() => clearScene(p.engine));

const data = (ref: string) => p.engine.state.data.cells.get(ref)!.obj?.data as Structure;
const reprParams = () => p.engine.state.data.cells.get(one.cartoon)!.transform.params;

describe('switches keep the structure, its components and looks (F-SCENE-13)', () => {
  it('an assembly switch updates the structure cell in place; components re-resolve, looks stay', async () => {
    // loaded as its first assembly: that one again changes nothing (EC-9)
    expect((await p.run('structure.set-assembly', { structure: one.structure, assembly: '1' })).changed).toBe(false);
    expect((await p.run('structure.set-assembly', { structure: one.structure, assembly: 'model' })).changed).toBe(true);
    const before = { component: data(one.polymer), params: reprParams() };
    const r = await p.run('structure.set-assembly', { structure: one.structure, assembly: '1' });
    expect(r.changed).toBe(true);
    expect(p.models.scene.roots.value.map((n) => n.id)).toEqual([one.structure]);
    expect(p.models.scene.children(one.structure, 'components').value.map((n) => n.id)).toEqual([one.polymer]);
    expect(p.models.scene.children(one.polymer).value.map((n) => n.id)).toEqual([one.cartoon]);
    // re-resolved from its target over the new structure; the representation's params unchanged
    expect(data(one.polymer)).not.toBe(before.component);
    expect(data(one.polymer).elementCount).toBe(before.component.elementCount);
    expect(reprParams()).toEqual(before.params);
  });

  it('the same assembly again changes nothing (EC-9); an unknown one names those there are', async () => {
    expect((await p.run('structure.set-assembly', { structure: one.structure, assembly: '1' })).changed).toBe(false);
    await expect(p.run('structure.set-assembly', { structure: one.structure, assembly: '7' })).rejects.toMatchObject({
      code: 'struct.structure.no-assembly',
      data: { assemblies: ['1'] },
    });
    expect((await p.run('structure.set-assembly', { structure: one.structure, assembly: 'model' })).changed).toBe(true);
  });

  it('a symmetry switch is one in-place update too; an unknown kind is refused', async () => {
    await expect(
      p.run('structure.set-symmetry', { structure: one.structure, symmetry: 'nonsense' }),
    ).rejects.toMatchObject({ code: 'struct.structure.no-symmetry' });
    const r = await p.run('structure.set-symmetry', {
      structure: one.structure,
      symmetry: 'symmetry-mates',
      params: { radius: 2 },
    });
    expect(r.changed).toBe(true);
    expect(data(one.structure).units.length).toBeGreaterThan(1);
    expect(p.models.scene.get(one.polymer)).toBeDefined();
    await p.run('structure.set-symmetry', { structure: one.structure, symmetry: 'model' });
    expect(data(one.structure).units.length).toBe(3);
  });

  it('a model switch moves to another model of the trajectory, keeping ids', async () => {
    const nmr = await load1cbs(p.engine, '1grm', exampleCif('1grm_updated.cif'));
    const r = await p.run('structure.set-model', { structure: nmr.structure, model: 1 });
    expect(r).toMatchObject({ changed: true });
    expect(r.message).toMatch(/model 2 of \d+/);
    expect(p.models.scene.children(nmr.structure, 'components').value.map((n) => n.id)).toEqual([nmr.polymer]);
    expect((await p.run('structure.set-model', { structure: nmr.structure, model: 1 })).changed).toBe(false);
    await expect(p.run('structure.set-model', { structure: nmr.structure, model: 99 })).rejects.toMatchObject({
      code: 'struct.structure.no-model',
    });
    await expect(p.run('structure.set-model', { structure: one.structure, model: 1 })).rejects.toMatchObject({
      code: 'struct.structure.no-model',
    });
    await p.run('structure.remove', { structure: nmr.structure });
  });
});

describe('structure.transform, reset-transform', () => {
  it('moves the structure and what hangs from it; the same matrix again changes nothing', async () => {
    const x = data(one.polymer).boundary.sphere.center[0];
    const m = Mat4.fromTranslation(Mat4(), [10, 0, 0]);
    expect((await p.run('structure.transform', { structure: one.structure, matrix: m })).changed).toBe(true);
    expect(data(one.polymer).boundary.sphere.center[0]).toBeCloseTo(x + 10, 3);
    expect(p.models.scene.get(one.polymer)?.parent).toBe(one.structure);
    expect((await p.run('structure.transform', { structure: one.structure, matrix: m })).changed).toBe(false);
    expect((await p.run('structure.reset-transform', { structure: one.structure })).changed).toBe(true);
    expect(data(one.polymer).boundary.sphere.center[0]).toBeCloseTo(x, 3);
    expect((await p.run('structure.reset-transform', { structure: one.structure })).changed).toBe(false);
  });
});

describe('structure.compute-properties (F-STRUCT-9)', () => {
  it('attaches each on demand; once on, again changes nothing', async () => {
    const prop = countingProperty('test-counting');
    p.engine.customStructureProperties.register(prop.provider, false);
    try {
      const r = await p.run('structure.compute-properties', {
        structure: one.structure,
        properties: ['test-counting'],
      });
      expect(r.changed).toBe(true);
      expect(p.models.properties.status(one.structure, 'test-counting').value).toEqual({ state: 'ready' });
      const again = await p.run('structure.compute-properties', {
        structure: one.structure,
        properties: ['test-counting'],
      });
      expect(again.changed).toBe(false);
      expect(prop.computed()).toBe(1);
      await expect(
        p.run('structure.compute-properties', { structure: one.structure, properties: ['nope'] }),
      ).rejects.toMatchObject({ code: 'struct.properties.unknown' });
    } finally {
      p.engine.customStructureProperties.unregister('test-counting');
    }
  });
});

describe("structure.list-properties (v5's Source panel)", () => {
  type Row = { id: string; state: string; issue?: { code: string; message: string }; params: Record<string, unknown> };
  const list = async () => (await p.run('structure.list-properties', { structure: one.structure })).data as Row[];

  it('lists the providers that apply with their state; a computed one is ready', async () => {
    const prop = countingProperty('test-listed');
    p.engine.customStructureProperties.register(prop.provider, false);
    try {
      expect((await list()).find((r) => r.id === 'test-listed')).toMatchObject({ state: 'absent' });
      await p.run('structure.compute-properties', { structure: one.structure, properties: ['test-listed'] });
      expect((await list()).find((r) => r.id === 'test-listed')).toMatchObject({ state: 'ready' });
    } finally {
      p.engine.customStructureProperties.unregister('test-listed');
    }
  });

  it("reads the engine's data: one computed outside the plugin (a representation's) is computed", async () => {
    const prop = countingProperty('test-on-data');
    p.engine.customStructureProperties.register(prop.provider, false);
    try {
      const data = p.engine.state.data.cells.get(one.structure)!.obj!.data as Structure;
      await p.engine.runTask(
        Task.create('attach', (runtime) =>
          prop.provider.attach({ runtime, assetManager: p.engine.managers.asset }, data, undefined, true),
        ),
      );
      expect((await list()).find((r) => r.id === 'test-on-data')).toMatchObject({ state: 'ready' });
    } finally {
      p.engine.customStructureProperties.unregister('test-on-data');
    }
  });

  it("keeps a failure's issue", async () => {
    const prop = countingProperty('test-fails', { fails: true });
    p.engine.customStructureProperties.register(prop.provider, false);
    try {
      await p
        .run('structure.compute-properties', { structure: one.structure, properties: ['test-fails'] })
        .catch(() => undefined);
      const row = (await list()).find((r) => r.id === 'test-fails')!;
      expect(row.state).toBe('failed');
      expect(row.issue).toMatchObject({ code: 'struct.properties.failed' });
      expect(row.issue!.message).toContain('the service is down');
    } finally {
      p.engine.customStructureProperties.unregister('test-fails');
    }
  });

  it("offers the provider's own params; computed with them again", async () => {
    let level = 0;
    const provider = CustomStructureProperty.createProvider({
      label: 'Test levels',
      descriptor: CustomPropertyDescriptor({ name: 'test-levels' }),
      type: 'local',
      defaultParams: { level: PD.Numeric(1, { min: 0, max: 9 }) },
      getParams: () => ({ level: PD.Numeric(1, { min: 0, max: 9 }) }),
      isApplicable: () => true,
      obtain: async (_ctx, _data, props) => {
        level = props.level;
        return { value: props.level };
      },
    });
    p.engine.customStructureProperties.register(provider, false);
    try {
      const row = (await list()).find((r) => r.id === 'test-levels')!;
      expect(Object.keys(row.params)).toEqual(['level']);
      await p.run('structure.compute-properties', { structure: one.structure, properties: ['test-levels'] });
      expect(level).toBe(1);
      const again = await p.run('structure.compute-properties', {
        structure: one.structure,
        properties: ['test-levels'],
        params: { 'test-levels': { level: 4 } },
      });
      expect(again.changed).toBe(true);
      expect(level).toBe(4);
    } finally {
      p.engine.customStructureProperties.unregister('test-levels');
    }
  });
});

describe('structure.remove (F-STRUCT-7)', () => {
  it('removes the structure with its plumbing; another loaded stays', async () => {
    const two = await load1cbs(p.engine, 'again');
    const cells = p.engine.state.data.cells.size;
    await p.run('structure.remove', { structure: two.structure });
    expect(p.engine.state.data.cells.has(two.data)).toBe(false);
    expect(p.engine.state.data.cells.size).toBeLessThan(cells);
    expect(p.models.scene.roots.value.map((n) => n.id)).toEqual([one.structure]);
    await expect(p.run('structure.remove', { structure: two.structure })).rejects.toMatchObject({
      code: 'struct.scene.not-found',
    });
  });
});

describe('structure.set-bonds (F-STRUCT-3)', () => {
  it('sets where bonds come from as desired state; an unknown provider names those there are', async () => {
    const bonds = () =>
      (
        p.engine.state.data.cells.get(one.structure)!.transform.params as {
          type: { params: { bonds?: { name: string } } };
        }
      ).type.params.bonds?.name;
    expect((await p.run('structure.set-bonds', { structure: one.structure, provider: 'per-unit' })).changed).toBe(true);
    expect(bonds()).toBe('per-unit');
    expect((await p.run('structure.set-bonds', { structure: one.structure, provider: 'per-unit' })).changed).toBe(
      false,
    );
    await expect(p.run('structure.set-bonds', { structure: one.structure, provider: 'nope' })).rejects.toMatchObject({
      code: 'struct.structure.no-bonds',
      data: { providers: expect.arrayContaining(['none']) },
    });
  });
});

describe('structure.show-unit-cell (F-STRUCT-4)', () => {
  it('shows the unit cell as its own row, then its eye; again changes nothing', async () => {
    expect((await p.run('structure.show-unit-cell', { structure: one.structure, visible: false })).changed).toBe(false);
    expect((await p.run('structure.show-unit-cell', { structure: one.structure, visible: true })).changed).toBe(true);
    const cell = p.models.scene.roots.value.find((n) => n.kind === 'shape');
    expect(cell?.visible).toBe(true);
    // shown beside the structure: the camera stays (graphics canvas.md, `addition`)
    const { repr } = p.engine.state.data.cells.get(cell!.id)!.obj!.data as { repr: { state: object } };
    expect(repr.state).toMatchObject({ addition: true });
    expect((await p.run('structure.show-unit-cell', { structure: one.structure, visible: true })).changed).toBe(false);
    expect((await p.run('structure.show-unit-cell', { structure: one.structure, visible: false })).changed).toBe(true);
    expect(p.models.scene.get(cell!.id)?.visible).toBe(false);
  });

  it('structure.remove-unit-cell: the cell the eye made removed, hidden or shown; none drawn changes nothing; one step', async () => {
    expect((await p.run('structure.remove-unit-cell', { structure: one.structure })).changed).toBe(false);
    await p.run('structure.show-unit-cell', { structure: one.structure, visible: true });
    await p.run('structure.show-unit-cell', { structure: one.structure, visible: false });
    const steps = p.models.history.steps.value.length;
    const r = await p.run('structure.remove-unit-cell', { structure: one.structure });
    expect(r).toMatchObject({ changed: true, message: "Removed the unit cell of '1CBS'" });
    expect(p.models.scene.roots.value.some((n) => n.kind === 'shape')).toBe(false);
    expect(p.models.history.steps.value.length).toBe(steps + 1);
    // the eye makes it again
    expect((await p.run('structure.show-unit-cell', { structure: one.structure, visible: true })).changed).toBe(true);
  });

  it("the cell is the model's (owned by its structure's row, one a model), and a structure with a crystal cell says so in its facts", async () => {
    await p.run('structure.show-unit-cell', { structure: one.structure, visible: true });
    const cell = p.models.scene.roots.value.find((n) => n.kind === 'shape');
    expect(cell).toMatchObject({ owned: true, model: p.models.scene.get(one.structure)?.model });
    expect(cell!.model).toBeTruthy();
  });

  it("a cell made some other way (a preset's, a session's) is the model's: found, never a second", async () => {
    const modelRef = p.engine.state.data.cells.get(one.structure)!.transform.parent;
    await p.engine.build().to(modelRef).apply(ModelUnitcell3D).commit();
    const shapes = () => p.models.scene.roots.value.filter((n) => n.kind === 'shape');
    expect(shapes()).toHaveLength(1);
    expect(shapes()[0]).toMatchObject({ owned: true, model: p.models.scene.get(one.structure)?.model });
    expect((await p.run('structure.show-unit-cell', { structure: one.structure, visible: true })).changed).toBe(false);
    expect(shapes()).toHaveLength(1);
    const facts = p.models.scene.facts(one.structure);
    await p.settle();
    expect(facts.value).toMatchObject({ spaceGroup: expect.any(String), densityMap: true });
  });

  it("its v5 properties by path on the cell's node (opacity, quality, ref, attachment, the advanced ones): one step each; a bad value refused; a node that is no unit cell refused", async () => {
    await expect(
      p.run('structure.update-unit-cell', { ref: one.structure, path: 'alpha', value: 0.5 }),
    ).rejects.toMatchObject({ code: 'struct.structure.no-unit-cell' });
    await p.run('structure.show-unit-cell', { structure: one.structure, visible: true });
    const cell = p.models.scene.roots.value.find((n) => n.kind === 'shape')!;
    const update = (path: string, value: unknown) => p.run('structure.update-unit-cell', { ref: cell.id, path, value });
    const params = () => p.engine.state.data.cells.get(cell.id)!.transform.params as Record<string, unknown>;
    const steps = p.models.history.steps.value.length;
    expect((await update('alpha', 0.5)).changed).toBe(true);
    expect((await update('ref', 'origin')).changed).toBe(true);
    expect((await update('attachment', 'center')).changed).toBe(true);
    expect((await update('cellScale', 3)).changed).toBe(true);
    expect(params()).toMatchObject({ alpha: 0.5, ref: 'origin', attachment: 'center', cellScale: 3 });
    expect(p.models.history.steps.value.length).toBe(steps + 4);
    expect((await update('alpha', 0.5)).changed).toBe(false);
    await expect(update('ref', 'nowhere')).rejects.toMatchObject({ code: 'struct.representation.bad-value' });
    await expect(update('nope', 1)).rejects.toMatchObject({ code: 'struct.representation.no-path' });
    // the cell's node reads its params and their definition (the row's inspector form)
    const read = await p.run<{ definition: Record<string, unknown> }>('scene.read-node', { node: cell.id });
    expect(Object.keys(read.data!.definition)).toEqual(
      expect.arrayContaining(['alpha', 'quality', 'ref', 'attachment', 'cellColor', 'cellScale']),
    );
  });

  it('a model without a cell has none', async () => {
    const nmr = await load1cbs(p.engine, '1grm', exampleCif('1grm_updated.cif'));
    await expect(p.run('structure.show-unit-cell', { structure: nmr.structure, visible: true })).rejects.toMatchObject({
      code: 'struct.structure.no-unit-cell',
    });
  });
});

describe('a structure from a trajectory has no model cell', () => {
  it('a model switch of it says so', async () => {
    const trajectory = p.engine.state.data.cells.get(one.model)!.transform.parent;
    const s = await p.engine.build().to(trajectory).apply(StructureFromTrajectory).commit();
    await expect(p.run('structure.set-model', { structure: s.ref, model: 0 })).rejects.toMatchObject({
      code: 'struct.structure.no-models',
    });
  });
});
