/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import {
  SaccharideColors,
  SaccharideCompIdMap,
  SaccharideShape,
  getSaccharideShape,
} from '@molstar/model/model/structure/structure/carbohydrates/constants';
import { Color } from '@molstar/core/util/color';
import { clearScene, load1cbs, type SceneTestPlugin, sceneTestPlugin } from '../../models/_test/scene-fixture.js';
import type { SceneNode } from '../../models/scene-types.js';
import { entitiesChainKey, entitiesRowSelect } from '../../models/scene-facts.js';
import { HiddenContentsTag, hiddenContents } from '../../models/scene.js';
import type { StructFeature } from '../../spec.js';
import { DefaultStructPluginSpec } from '../../spec-default.js';
import { entitiesCif } from '../../testing.js';

// The Entities group's rows (plugin › Scene › Entities): their leaves (a polymer's and water's chains, a ligand's and a
// glycan's residues, one per instance), v5's label and author ids where they differ, a glycan's SNFG symbols; and a row
// as a target (`@<row id>`): focus, selection and visibility read its atoms.

let p: SceneTestPlugin;
beforeAll(async () => {
  p = await sceneTestPlugin({ features: DefaultStructPluginSpec().features as StructFeature[] });
});
afterAll(() => p.dispose());
afterEach(async () => {
  await p.run('focus.clear').catch(() => undefined);
  await clearScene(p.engine);
  await p.settle();
});

async function loadEntities() {
  const engine = p.engine;
  const data = await engine.builders.data.rawData({ data: entitiesCif(), label: 'entities' });
  const trajectory = await engine.builders.structure.parseTrajectory(data, 'mmcif');
  const model = await engine.builders.structure.createModel(trajectory);
  const structure = await engine.builders.structure.createStructure(model);
  await engine.builders.structure.tryCreateComponentStatic(structure, 'all');
  await p.settle();
  return structure.ref;
}

/** The Entities group read: each entity and its leaves. */
async function entities(structure: string) {
  const scene = p.models.scene;
  scene.children(structure, 'entities');
  await p.settle();
  const out = new Map<string, readonly SceneNode[]>();
  for (const e of scene.children(structure, 'entities').value) out.set(e.label, scene.children(e.id).value);
  return { list: scene.children(structure, 'entities').value, leaves: out };
}

describe("the Entities group's leaves", () => {
  it('a polymer: its chains; a ligand: its residues, one per instance; water: a chain each; label and auth apart', async () => {
    const s = await loadEntities();
    const { leaves } = await entities(s);
    const labels = (name: string) => leaves.get(name)!.map((n) => [n.kind, n.label]);
    expect(labels('Cytochrome P450 3A4')).toEqual([['chain', 'A']]);
    expect(labels('PROTOPORPHYRIN IX CONTAINING FE')).toEqual([
      ['residue', 'HEM 508 | A [B in the file]'],
      ['residue', 'HEM 509 | B [F in the file]'],
    ]);
    expect(labels('water')).toEqual([
      ['chain', 'A [C in the file]'],
      ['chain', 'B [G in the file]'],
    ]);
    const hem = leaves.get('PROTOPORPHYRIN IX CONTAINING FE')![0];
    expect(hem.id).toBe(`${s}/entities/2/B/508`);
    expect(p.models.scene.structureOf(hem.id)).toBe(s);
  });

  it('1CBS: the ligand REA is its residue, the polymer its chain', async () => {
    const one = await load1cbs(p.engine);
    await p.settle();
    const { list, leaves } = await entities(one.structure);
    const rea = list.find((e) => leaves.get(e.label)![0]?.kind === 'residue')!;
    expect(leaves.get(rea.label)!.map((n) => n.label)).toEqual(['REA 200 | A [B in the file]']);
  });
});

describe('branched entities: their saccharides with SNFG symbols', () => {
  it('named by their composition without a description; each residue its symbol from the engine’s map', async () => {
    const s = await loadEntities();
    const { list, leaves } = await entities(s);
    expect(list.map((e) => e.label)).toContain('Man3GlcNAc2');
    const glycan = leaves.get('Man3GlcNAc2')!;
    expect(glycan.map((n) => n.label)).toEqual([
      'NAG 701 | A [D in the file]',
      'NAG 702 | A [D in the file]',
      'BMA 703 | A [D in the file]',
      'MAN 704 | A [D in the file]',
      'MAN 705 | A [D in the file]',
    ]);
    const hex = (c: Color) => Color.toHexStyle(c);
    for (const n of glycan) {
      const comp = SaccharideCompIdMap.get(n.label.slice(0, 3))!;
      expect(n.saccharide).toMatchObject({ abbr: comp.abbr, colors: [hex(comp.color)] });
    }
    expect(glycan[0].saccharide).toMatchObject({ shape: 'cube', abbr: 'GlcNAc' });
    expect(glycan[2].saccharide).toMatchObject({
      shape: 'sphere',
      abbr: 'Man',
      name: expect.stringMatching(/\(BMA\)$/),
    });
    expect(getSaccharideShape(SaccharideCompIdMap.get('MAN')!.type)).toBe(SaccharideShape.FilledSphere);
  });

  it('a described glycan keeps its description; an unknown saccharide gets the unknown symbol', async () => {
    const s = await loadEntities();
    const { leaves } = await entities(s);
    const [xys, zzz] = leaves.get('xylosylated glycan')!;
    expect(xys.saccharide).toMatchObject({
      shape: 'star',
      abbr: 'Xyl',
      colors: [Color.toHexStyle(SaccharideColors.Orange)],
    });
    expect(zzz.saccharide).toMatchObject({
      shape: 'flat-hexagon',
      abbr: 'Unk',
      colors: [Color.toHexStyle(SaccharideColors.Secondary)],
    });
  });
});

describe('an Entities row as a target', () => {
  it('focus.set on a ligand residue focuses its atoms (no "No structure or component")', async () => {
    const s = await loadEntities();
    const { leaves } = await entities(s);
    const hem = leaves.get('PROTOPORPHYRIN IX CONTAINING FE')![1];
    const r = await p.plugin.commands.run('focus.set', { target: `@${hem.id}` });
    expect(r.ok, r.ok ? '' : r.message).toBe(true);
    await p.settle();
    const focused = p.models.focus.current.value!;
    expect(p.plugin.targets.resolve(focused.target).count.residues).toBe(1);
    expect(focused.label).toMatch(/HEM 509/);
  });

  it('an entity, a chain: focus, selection and hover read their atoms', async () => {
    const s = await loadEntities();
    const { list, leaves } = await entities(s);
    const protein = list.find((e) => e.label === 'Cytochrome P450 3A4')!;
    for (const id of ['focus.set', 'selection.set', 'hover.set']) {
      const r = await p.plugin.commands.run(id, {
        target: `@${protein.id}`,
        ...(id === 'hover.set' ? { surface: 'scene' } : {}),
      });
      expect(r.ok, `${id}: ${r.ok ? '' : r.message}`).toBe(true);
    }
    expect(p.plugin.targets.resolve(`@${protein.id}`).count.residues).toBe(3);
    const water = leaves.get('water')![1];
    expect(p.plugin.targets.resolve(`@${water.id}`).count.residues).toBe(1);
  });

  it('a residue row hides through contents.set-visibility and reads hidden', async () => {
    const s = await loadEntities();
    const { leaves } = await entities(s);
    const hem = leaves.get('PROTOPORPHYRIN IX CONTAINING FE')![0];
    await p.run('contents.set-visibility', { structure: s, target: `@${hem.id}`, visible: false });
    const after = await entities(s);
    const rows = after.leaves.get('PROTOPORPHYRIN IX CONTAINING FE')!;
    expect(rows.map((n) => n.visible)).toEqual([false, true]);
  });
});

describe("a branched entity's composition", () => {
  it('counts one instance: two copies of the glycan still read Man3GlcNAc2', async () => {
    const engine = p.engine;
    const data = await engine.builders.data.rawData({ data: entitiesCif({ glycanCopy: true }), label: 'two glycans' });
    const trajectory = await engine.builders.structure.parseTrajectory(data, 'mmcif');
    const model = await engine.builders.structure.createModel(trajectory);
    const structure = await engine.builders.structure.createStructure(model);
    await p.settle();
    const { list, leaves } = await entities(structure.ref);
    expect(list.map((e) => e.label)).toContain('Man3GlcNAc2');
    expect(leaves.get('Man3GlcNAc2')!).toHaveLength(10);
  });
});

describe("an older session's hidden chains", () => {
  it('a chain hidden in the author form (`<entity>/<auth>`) reads hidden, and shows again from its row', async () => {
    const s = await loadEntities();
    const eq = (property: string, value: string) => ({
      head: { name: 'core.rel.eq' },
      args: [{ head: { name: `structure-query.atom-property.macromolecular.${property}` } }, value],
    });
    const old = {
      id: `${s}/entities/3/A`,
      select: {
        expression: {
          head: { name: 'structure-query.generator.atom-groups' },
          args: { 'entity-test': eq('label_entity_id', '3'), 'chain-test': eq('auth_asym_id', 'A') },
        },
      },
    };
    const b = p.engine.build();
    b.to(s).tag(`${HiddenContentsTag}${JSON.stringify([old])}`);
    await b.commit();
    await p.settle();
    const { leaves } = await entities(s);
    expect(leaves.get('water')!.map((n) => [n.label, n.visible])).toEqual([
      ['A [C in the file]', false],
      ['B [G in the file]', true],
    ]);
    const water = leaves.get('water')![0];
    await p.run('contents.set-visibility', { structure: s, target: `@${water.id}`, visible: true });
    expect(hiddenContents(p.engine.state.data.cells.get(s)!.transform.tags)).toEqual([]);
    expect((await entities(s)).leaves.get('water')!.every((n) => n.visible)).toBe(true);
  });
});

describe("an Entities row's id parts", () => {
  it('a composite operator (a space) or a `/` in a part: encoded, read back whole', () => {
    const key = entitiesChainKey('A/1', '1_555 2_555');
    const select = entitiesRowSelect(`s1/entities/1/${key}/508`) as { expression: { args: Record<string, unknown> } };
    const text = JSON.stringify(select.expression.args['chain-test']);
    expect(text).toContain('"A/1"');
    expect(text).toContain('"1_555 2_555"');
    expect(entitiesRowSelect('s1/entities/1/A 1_555 2_555')).toBeUndefined();
    expect(entitiesChainKey('B')).toBe('B');
  });
});
