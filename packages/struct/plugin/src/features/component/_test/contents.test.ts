/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { clearScene, load1cbs, type SceneTestPlugin, sceneTestPlugin } from '../../../models/_test/scene-fixture.js';
import type { StructureContents } from '../index.js';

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

describe('contents.get (F-SCENE-7)', () => {
  it('lists the entities with their chains and counts, each with its eye', async () => {
    const c = (await p.run<StructureContents>('contents.get', { structure: one.structure })).data!;
    expect(c.facts.atoms).toBe(1213);
    expect(c.entities.map((e) => e.kind).sort()).toEqual(['non-polymer', 'polymer', 'water']);
    expect(c.entities.every((e) => e.visible && e.chains.length === 1)).toBe(true);
    expect(p.command('contents.get')).toMatchObject({ effect: 'read', safe: true });
  });
});

describe('contents.set-visibility (F-COMP-5)', () => {
  it('hides an entity from the components without removing them; an emptied one comes back when shown', async () => {
    const ligand = (await p.run<{ ref: string }>('component.add', { target: 'ligand' })).data!.ref;
    const c = (await p.run<StructureContents>('contents.get', { structure: one.structure })).data!;
    const rea = c.entities.find((e) => e.kind === 'non-polymer')!;
    const polymerAtoms = atoms(one.polymer);

    const r = await p.run('contents.set-visibility', {
      structure: one.structure,
      target: `@${rea.id}`,
      visible: false,
    });
    expect(r.changed).toBe(true);
    expect(p.models.scene.get(ligand)).toBeDefined();
    expect(atoms(ligand)).toBe(0);
    expect(atoms(one.polymer)).toBe(polymerAtoms);
    const after = (await p.run<StructureContents>('contents.get', { structure: one.structure })).data!;
    expect(after.entities.find((e) => e.id === rea.id)?.visible).toBe(false);
    expect(
      (await p.run('contents.set-visibility', { structure: one.structure, target: `@${rea.id}`, visible: false }))
        .changed,
    ).toBe(false);

    // a component added while it is hidden leaves it out too
    const all = (await p.run<{ ref: string }>('component.add', { target: 'all' })).data!.ref;
    const allWithout = atoms(all)!;

    await p.run('contents.set-visibility', { structure: one.structure, target: `@${rea.id}`, visible: true });
    expect(atoms(ligand)).toBe(22);
    expect(atoms(all)).toBe(allWithout + 22);
  });

  it('hiding the ligand’s entity rewrites only its component: nothing passes through pending, its representation stays named', async () => {
    const ligand = (await p.run<{ ref: string }>('component.add', { target: 'ligand' })).data!.ref;
    const repr = (
      await p.engine.builders.structure.representation.addRepresentation(ligand, { type: 'ball-and-stick' })
    ).ref;
    const c = (await p.run<StructureContents>('contents.get', { structure: one.structure })).data!;
    const rea = c.entities.find((e) => e.kind === 'non-polymer')!;
    const cells = p.engine.state.data.cells;
    const version = (ref: string) => cells.get(ref)!.transform.version;
    const before = { structure: version(one.structure), polymer: version(one.polymer), cartoon: version(one.cartoon) };
    const pending: string[] = [];
    const sub = p.engine.state.data.events.cell.stateUpdated.subscribe(({ ref, cell }) => {
      if (cell.status === 'pending') pending.push(ref);
    });
    await p.run('contents.set-visibility', { structure: one.structure, target: `@${rea.id}`, visible: false });
    sub.unsubscribe();
    // the structure keeps its version (the list is its flag), the polymer holds no ligand: untouched
    expect({
      structure: version(one.structure),
      polymer: version(one.polymer),
      cartoon: version(one.cartoon),
    }).toEqual(before);
    expect(pending.filter((r) => r !== ligand && r !== repr)).toEqual([]);
    expect(cells.get(one.structure)!.state.hiddenParts).toHaveLength(1);
    // the emptied ligand's representation ends ok, its row named, not loading
    expect(cells.get(repr)!.status).toBe('ok');
    for (const ref of [one.structure, one.polymer, one.cartoon, ligand, repr])
      expect(p.models.scene.get(ref)?.state).toBe('ok');
    expect(p.models.scene.get(repr)?.label).toBeTruthy();
    const after = (await p.run<StructureContents>('contents.get', { structure: one.structure })).data!;
    expect(after.entities.find((e) => e.id === rea.id)?.visible).toBe(false);
    await p.run('contents.set-visibility', { structure: one.structure, target: `@${rea.id}`, visible: true });
    expect(atoms(ligand)).toBe(22);
    expect(cells.get(one.structure)!.state.hiddenParts).toBeUndefined();
  });

  it('hides a chain row, and any target', async () => {
    const c = (await p.run<StructureContents>('contents.get', { structure: one.structure })).data!;
    const chain = c.entities.find((e) => e.kind === 'polymer')!.chains[0];
    await p.run('contents.set-visibility', { structure: one.structure, target: `@${chain.id}`, visible: false });
    // the engine's polymer component is null when empty: its cell, and so its node, stay
    expect(atoms(one.polymer) ?? 0).toBe(0);
    expect(p.models.scene.get(one.polymer)).toBeDefined();
    await p.run('contents.set-visibility', { structure: one.structure, target: 'water', visible: false });
    const hidden = (await p.run<StructureContents>('contents.get', { structure: one.structure })).data!;
    expect(hidden.entities.find((e) => e.kind === 'polymer')!.chains[0].visible).toBe(false);
    await expect(
      p.run('contents.set-visibility', { structure: one.structure, target: '@nope', visible: false }),
    ).rejects.toMatchObject({ code: 'struct.scene.not-found' });
  });
});

describe('a target with no structure to apply it to', () => {
  it('fails with its code when every structure is hidden (F-STRUCT-8)', async () => {
    await p.run('scene.set-visibility', { node: one.structure, visible: false });
    await expect(p.run('component.add', { target: 'water' })).rejects.toMatchObject({
      code: 'struct.target.no-structure',
    });
    expect((await p.run('component.add', { target: 'water', structures: [one.structure] })).changed).toBe(true);
  });
});

describe('hidden contents on a component made without its target tag', () => {
  it("a builder's component keeps its target from the first rewrite: shown again, its atoms come back", async () => {
    const before = atoms(one.polymer)!;
    const tags = () =>
      (p.engine.state.data.cells.get(one.polymer)!.transform.tags ?? []).filter((t) => t.startsWith('struct:target:'));
    expect(tags()).toEqual([]);
    await p.run('contents.set-visibility', { structure: one.structure, target: 'protein', visible: false });
    expect(atoms(one.polymer) ?? 0).toBe(0);
    await p.run('contents.set-visibility', { structure: one.structure, target: 'protein', visible: true });
    expect(atoms(one.polymer)).toBe(before);
    expect(tags()).toHaveLength(1);
  });
});
