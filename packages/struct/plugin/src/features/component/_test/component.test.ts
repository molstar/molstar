/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { clearScene, load1cbs, type SceneTestPlugin, sceneTestPlugin } from '../../../models/_test/scene-fixture.js';
import { StructSceneModel } from '../../../models/scene.js';
import { componentTarget, modifyTarget } from '../index.js';
import { readTarget, type Target } from '../target.js';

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

const atoms = (ref: string) => (p.engine.state.data.cells.get(ref)!.obj?.data as Structure | undefined)?.elementCount;

describe('component.add: a component is a target', () => {
  it('adds a component from a keyword, under the structure, holding the target (F-COMP-1)', async () => {
    const r = await p.run<{ ref: string }>('component.add', { target: 'ligand', label: 'Retinoic acid' });
    expect(r.changed).toBe(true);
    const ref = r.data!.ref;
    expect(p.models.scene.get(ref)).toMatchObject({
      kind: 'component',
      label: 'Retinoic acid',
      parent: one.structure,
      tags: [],
    });
    expect(componentTarget(p.engine, ref)).toEqual({ select: { keyword: 'ligand' } });
    expect(atoms(ref)).toBe(22);
  });

  it('of a structure that is gone is refused, as a selection is: never made in another', async () => {
    const two = await load1cbs(p.engine);
    const target = { structures: [two.structure], select: { address: 'A:12' } };
    await p.engine.build().delete(two.data).commit();
    const before = p.models.scene.children(one.structure, 'components').value.length;
    await expect(p.run('component.add', { target })).rejects.toMatchObject({ code: 'struct.target.no-structure' });
    await expect(p.run('component.add', { target: 'water', structures: [two.structure] })).rejects.toMatchObject({
      code: 'struct.target.no-structure',
    });
    expect(p.models.scene.children(one.structure, 'components').value).toHaveLength(before);
  });

  it('`checkExisting`: the same structure and target again returns the existing one, changed: false (EC-9)', async () => {
    const first = (await p.run<{ ref: string }>('component.add', { target: 'water' })).data!.ref;
    const again = await p.run<{ ref: string }>('component.add', {
      target: { select: { keyword: 'water' } },
      checkExisting: true,
    });
    expect(again).toMatchObject({ changed: false, data: { ref: first } });
    expect(p.models.scene.children(one.structure, 'components').value.filter((c) => c.id === first)).toHaveLength(1);
  });

  it("v5's default: without `checkExisting` the same target again is another component", async () => {
    expect(
      (p.command('component.add')!.params!() as { checkExisting: { defaultValue: boolean } }).checkExisting
        .defaultValue,
    ).toBe(false);
    const first = (await p.run<{ ref: string }>('component.add', { target: 'water' })).data!.ref;
    const again = await p.run<{ ref: string }>('component.add', { target: 'water' });
    expect(again.changed).toBe(true);
    expect(again.data!.ref).not.toBe(first);
    const waters = p.models.scene
      .children(one.structure, 'components')
      .value.filter((c) => c.id === first || c.id === again.data!.ref);
    expect(waters).toHaveLength(2);
  });

  it('reads a MolScript query, and `@<node>` names a component', async () => {
    const r = await p.run<{ ref: string }>('component.add', {
      target: '(sel.atom.atom-groups :residue-test (= atom.label_comp_id REA))',
    });
    expect(componentTarget(p.engine, r.data!.ref)?.select).toMatchObject({ language: 'molscript' });
    expect(atoms(r.data!.ref)).toBe(22);
    const node = await p.run<{ ref: string }>('component.add', { target: `@${r.data!.ref}` });
    expect(node).toMatchObject({ changed: false, data: { ref: r.data!.ref } });
  });

  it('reads other text through the target reader: an address is a component; a broken query is never run', async () => {
    const r = await p.run<{ ref: string }>('component.add', { target: 'A:12-40' });
    expect(componentTarget(p.engine, r.data!.ref)).toEqual({ select: { address: 'A:12-40' } });
    expect(atoms(r.data!.ref)).toBeGreaterThan(0);
    await expect(p.run('component.add', { target: '(sel.atom.atom-groups' })).rejects.toMatchObject({
      code: 'struct.target.invalid-query',
    });
    await expect(p.run('component.add', { target: '' })).rejects.toMatchObject({ code: 'struct.target.unreadable' });
    expect(() => readTarget('A:12', (t) => ({ select: { query: t as string, language: 'pymol' } }))).not.toThrow();
  });
});

describe('component.rename, set-visibility, remove, list', () => {
  it('renames as desired state', async () => {
    const ref = (await p.run<{ ref: string }>('component.add', { target: 'ion' })).data!.ref;
    expect((await p.run('component.rename', { ref, label: 'Ions' })).changed).toBe(true);
    expect(p.models.scene.get(ref)?.label).toBe('Ions');
    expect((await p.run('component.rename', { ref, label: 'Ions' })).changed).toBe(false);
  });

  it('hides and shows a component, twice changes nothing', async () => {
    expect((await p.run('component.set-visibility', { ref: one.polymer, visible: false })).changed).toBe(true);
    expect((await p.run('component.set-visibility', { ref: one.polymer, visible: false })).changed).toBe(false);
    expect((await p.run('component.set-visibility', { ref: one.polymer, visible: true })).changed).toBe(true);
  });

  it('lists the components with their targets; removes one', async () => {
    await p.run('component.add', { target: 'ion', label: 'Ions' });
    const list = (await p.run<{ ref: string; label: string; target: Target }[]>('component.list')).data!;
    expect(list.map((c) => c.ref)).toContain(one.polymer);
    expect(list.find((c) => c.ref === one.polymer)?.target).toEqual({ select: { keyword: 'polymer' } });
    const ions = list.find((c) => c.label === 'Ions')!;
    await p.run('component.remove', { ref: ions.ref });
    expect(p.models.scene.get(ions.ref)).toBeUndefined();
    await expect(p.run('component.remove', { ref: ions.ref })).rejects.toMatchObject({
      code: 'struct.scene.not-found',
    });
    await expect(p.run('component.rename', { ref: one.cartoon, label: 'x' })).rejects.toMatchObject({
      code: 'struct.scene.not-found',
    });
  });
});

describe('component.modify: combine by target (F-COMP-2)', () => {
  it('a union adds atoms; the same union again changes nothing', async () => {
    const ref = (await p.run<{ ref: string }>('component.add', { target: 'ligand', label: 'Site' })).data!.ref;
    expect(atoms(ref)).toBe(22);
    expect((await p.run('component.modify', { ref, by: 'union', target: 'water' })).changed).toBe(true);
    expect(componentTarget(p.engine, ref)).toEqual({
      select: { combine: 'union', of: [{ keyword: 'ligand' }, { keyword: 'water' }] },
    });
    const withWater = atoms(ref)!;
    expect(withWater).toBeGreaterThan(22);
    expect((await p.run('component.modify', { ref, by: 'union', target: 'water' })).changed).toBe(false);
    expect(p.models.scene.get(ref)?.label).toBe('Site');
  });

  it('a subtraction removes atoms; without a target it is refused', async () => {
    const ref = (await p.run<{ ref: string }>('component.add', { target: 'all', label: 'Most' })).data!.ref;
    const all = atoms(ref)!;
    await p.run('component.modify', { ref, by: 'subtract', target: 'water' });
    expect(atoms(ref)).toBeLessThan(all);
    await expect(p.run('component.modify', { ref, by: 'union' })).rejects.toMatchObject({
      code: 'struct.component.no-target',
    });
  });

  it('modifyTarget keeps one flat list per operation', () => {
    const t: Target = { select: { keyword: 'ligand' } };
    const u = modifyTarget(t, 'union', { select: { keyword: 'water' } })!;
    const v = modifyTarget(u, 'union', { select: { keyword: 'ion' } })!;
    expect(v.select).toEqual({
      combine: 'union',
      of: [{ keyword: 'ligand' }, { keyword: 'water' }, { keyword: 'ion' }],
    });
    expect(modifyTarget(v, 'union', { select: { keyword: 'ion' } })).toBeUndefined();
  });
});

describe('component.modify by a node that is not there', () => {
  it('is not-found, never all', async () => {
    await expect(p.run('component.modify', { ref: one.polymer, by: 'union', target: '@nope' })).rejects.toMatchObject({
      code: 'struct.scene.not-found',
    });
  });
});

describe('sibling order follows the engine tree', () => {
  it('a component removed and undone sits where it was, in the model and after a full derivation', async () => {
    const water = (await p.run<{ ref: string }>('component.add', { target: 'water', label: 'Water' })).data!.ref;
    const order = () => p.models.scene.children(one.structure, 'components').value.map((n) => n.id);
    expect(order()).toEqual([one.polymer, water]);
    await p.run('component.remove', { ref: one.polymer });
    expect(order()).toEqual([water]);
    await p.run('history.undo');
    expect(order()).toEqual([one.polymer, water]);
    const fresh = new StructSceneModel(
      { state: p.engine.state.data, data: p.plugin.host.bridge.data },
      { schedule: (w) => w() },
    );
    expect(fresh.children(one.structure, 'components').value.map((n) => n.id)).toEqual([one.polymer, water]);
    fresh.dispose();
  });
});
