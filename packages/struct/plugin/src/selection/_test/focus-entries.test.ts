/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import { Focus, type FocusEntries } from '../../features/focus/index.js';
import { Selection } from '../../features/selection/index.js';
import {
  clearScene,
  load1cbs,
  type SceneTestPlugin,
  sceneFeatures,
  sceneTestPlugin,
} from '../../models/_test/scene-fixture.js';
import { QueryLanguages } from '../languages.js';

// What can be focused (plugin › Focus › Entries), v5's focus menu's entries: a ligand per residue instance, a branched
// entity per residue, a BIRD molecule per chain, polymers not listed; several focused at once with `add`.

let p: SceneTestPlugin;
beforeAll(async () => {
  p = await sceneTestPlugin({ features: [...sceneFeatures(), QueryLanguages, Selection, Focus] });
});
afterAll(() => p.dispose());
afterEach(async () => {
  await p.run('focus.clear').catch(() => undefined);
  await clearScene(p.engine);
  await p.settle();
});

/**
 * Chain A a polymer; HEM in B and C (one entity, two copies); a branched NAG-MAN in D; a BIRD peptide in E; REA in F
 * (an entity of one).
 */
function kindsCif() {
  const head = [
    'data_KINDS',
    '_entry.id KINDS',
    'loop_',
    '_entity.id',
    '_entity.type',
    '_entity.pdbx_description',
    "1 polymer 'Protein'",
    "2 non-polymer 'PROTOPORPHYRIN IX CONTAINING FE'",
    "3 branched 'mannose-NAG'",
    "4 polymer 'Peptide inhibitor'",
    "5 non-polymer 'RETINOIC ACID'",
    'loop_',
    '_pdbx_molecule.instance_id',
    '_pdbx_molecule.prd_id',
    '_pdbx_molecule.asym_id',
    '1 PRD_000001 E',
    'loop_',
    ...[
      'group_PDB',
      'id',
      'type_symbol',
      'label_atom_id',
      'label_comp_id',
      'label_asym_id',
      'label_entity_id',
      'label_seq_id',
      'Cartn_x',
      'Cartn_y',
      'Cartn_z',
      'auth_asym_id',
      'auth_seq_id',
      'pdbx_PDB_model_num',
    ].map((c) => `_atom_site.${c}`),
  ];
  const rows: [string, string, string, string, string, string, string][] = [
    // group, atom, comp, asym, entity, label seq, auth seq
    ['ATOM', 'CA', 'ALA', 'A', '1', '1', '1'],
    ['ATOM', 'CA', 'ALA', 'A', '1', '2', '2'],
    ['ATOM', 'CA', 'ALA', 'A', '1', '3', '3'],
    ['HETATM', 'FE', 'HEM', 'B', '2', '.', '201'],
    ['HETATM', 'NA', 'HEM', 'B', '2', '.', '201'],
    ['HETATM', 'FE', 'HEM', 'C', '2', '.', '202'],
    ['HETATM', 'NA', 'HEM', 'C', '2', '.', '202'],
    ['HETATM', 'C1', 'NAG', 'D', '3', '.', '301'],
    ['HETATM', 'C1', 'MAN', 'D', '3', '.', '302'],
    ['ATOM', 'CA', 'ALA', 'E', '4', '1', '1'],
    ['ATOM', 'CA', 'ALA', 'E', '4', '2', '2'],
    ['HETATM', 'C1', 'REA', 'F', '5', '.', '401'],
  ];
  const atoms = rows.map(
    ([g, atom, comp, asym, entity, seq, auth], i) =>
      `${g} ${i + 1} ${atom[0]} ${atom} ${comp} ${asym} ${entity} ${seq} ${i * 3}.0 0.0 0.0 ${asym} ${auth} 1`,
  );
  return `${[...head, ...atoms].join('\n')}\n`;
}

async function loadKinds() {
  const data = await p.engine.builders.data.rawData({ data: kindsCif(), label: 'kinds' });
  const trajectory = await p.engine.builders.structure.parseTrajectory(data, 'mmcif');
  const model = await p.engine.builders.structure.createModel(trajectory);
  const structure = await p.engine.builders.structure.createStructure(model);
  await p.settle();
  return structure.ref;
}

const entries = async () => (await p.run<readonly FocusEntries[]>('focus.entries')).data ?? [];

describe('focus entries', () => {
  it("lists v5's entries: a ligand per residue instance, branched per residue, BIRD per chain, no polymers", async () => {
    const ref = await loadKinds();
    const [one] = await entries();
    expect(one.structure).toBe(ref);
    const rows = one.entries.map((e) => ({ label: e.label, kind: e.kind, category: e.category }));
    const by = (kind: string) => rows.filter((r) => r.kind === kind);
    // two HEM copies, two rows, each its own residue
    expect(by('ligand').filter((r) => r.category.startsWith('PROTOPORPHYRIN'))).toHaveLength(2);
    expect(new Set(by('ligand').map((r) => r.label)).size).toBe(by('ligand').length);
    // an entity of one: its name first (v5)
    expect(rows.find((r) => r.category === 'RETINOIC ACID')?.label).toMatch(/^RETINOIC ACID: .*REA/);
    // a branched entity per residue
    expect(by('branched').map((r) => r.label)).toEqual([
      expect.stringContaining('NAG'),
      expect.stringContaining('MAN'),
    ]);
    // a BIRD molecule per chain, a single entry
    expect(by('bird')).toEqual([expect.objectContaining({ label: expect.stringMatching(/^Peptide inhibitor: /) })]);
    // polymers are not entries
    expect(rows.some((r) => r.category === 'Protein')).toBe(false);
  });

  it('an entry focuses its own atoms: HEM 202, not HEM 201', async () => {
    await loadKinds();
    const [one] = await entries();
    const hems = one.entries.filter((e) => e.category.startsWith('PROTOPORPHYRIN'));
    await p.run('focus.set', { target: hems[1].target });
    const loci = p.engine.managers.structure.focus.current?.loci;
    const count = loci ? loci.elements.reduce((a, e) => a + e.indices.length, 0) : 0;
    expect(count).toBe(2);
    expect(hems[1].label).toContain('202');
    expect(p.models.focus.current.value?.target).toEqual(hems[1].target);
    expect(hems[0].target).not.toEqual(hems[1].target);
  });

  it('add joins what is focused in the same structure (v5 shift-click); another structure focuses alone', async () => {
    await loadKinds();
    const [one] = await entries();
    const hems = one.entries.filter((e) => e.category.startsWith('PROTOPORPHYRIN'));
    await p.run('focus.set', { target: hems[0].target });
    await p.run('focus.set', { target: hems[1].target, add: true });
    const atoms = () =>
      p.engine.managers.structure.focus.current?.loci.elements.reduce((a, e) => a + e.indices.length, 0);
    expect(atoms()).toBe(4);
    expect(p.models.focus.current.value?.target.select).toMatchObject({ combine: 'union' });
    const other = await load1cbs(p.engine);
    await p.settle();
    await p.run('focus.set', { target: { structures: [other.structure], select: { keyword: 'ligand' } }, add: true });
    expect(p.models.focus.structure.value).toBe(other.structure);
    expect(p.models.focus.current.value?.target.select).toEqual({ keyword: 'ligand' });
  });

  it('lists per current structure, computed once per structure version', async () => {
    const a = await loadKinds();
    const b = (await load1cbs(p.engine)).structure;
    await p.settle();
    const all = await entries();
    expect(all.map((e) => e.structure).sort()).toEqual([a, b].sort());
    expect(all.find((e) => e.structure === b)?.entries.map((e) => e.label)).toEqual([
      expect.stringMatching(/^RETINOIC ACID: /),
    ]);
    const again = await entries();
    expect(again.find((e) => e.structure === a)?.entries[0].label).toBe(all[0].entries[0].label);
  });
});
