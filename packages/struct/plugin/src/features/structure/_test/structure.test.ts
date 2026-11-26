/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { Mat4 } from '@molstar/core/math/linear-algebra';
import { StructureFromTrajectory } from '@molstar/plugin/state/transforms/structure/hierarchy';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import {
  clearScene,
  load1cbs,
  exampleCif,
  type SceneTestPlugin,
  sceneTestPlugin,
} from '../../../models/_test/scene-fixture.js';
import { countingProperty } from '../../../models/_test/property-fixture.js';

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
  it('lists the providers that apply with their state; a computed one is ready', async () => {
    const prop = countingProperty('test-listed');
    p.engine.customStructureProperties.register(prop.provider, false);
    try {
      const before = (await p.run('structure.list-properties', { structure: one.structure })).data as readonly {
        id: string;
        state: string;
      }[];
      expect(before.find((r) => r.id === 'test-listed')).toMatchObject({ state: 'absent' });
      await p.run('structure.compute-properties', { structure: one.structure, properties: ['test-listed'] });
      const after = (await p.run('structure.list-properties', { structure: one.structure })).data as readonly {
        id: string;
        state: string;
      }[];
      expect(after.find((r) => r.id === 'test-listed')).toMatchObject({ state: 'ready' });
    } finally {
      p.engine.customStructureProperties.unregister('test-listed');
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
    expect((await p.run('structure.show-unit-cell', { structure: one.structure, visible: true })).changed).toBe(false);
    expect((await p.run('structure.show-unit-cell', { structure: one.structure, visible: false })).changed).toBe(true);
    expect(p.models.scene.get(cell!.id)?.visible).toBe(false);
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
