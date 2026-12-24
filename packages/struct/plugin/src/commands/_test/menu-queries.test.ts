/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The selection's queries in the command menu (plugin › Commands › Generated, the selection's queries): v5's queries
// by category under Select, each running `selection.set` with the group's shared Mode; a residue no structure holds
// greyed with why, a query of the selection greyed while nothing is selected; a part's keywords under its title.

import { MolScriptBuilder as MS } from '@molstar/struct-query-language/language/builder';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { Selection } from '../../features/selection/index.js';
import { load1cbs, type SceneTestPlugin, sceneFeatures, sceneTestPlugin } from '../../models/_test/scene-fixture.js';
import type { ScriptExpression } from '../../selection/types.js';
import type { StructFeature } from '../../spec.js';
import { Volume } from '../../features/volume/index.js';
import type { TargetKeyword } from '../../selection/types.js';
import { ccp4Map } from '../../testing.js';
import type { LoadResult } from '../../load/types.js';

/** A part adding one keyword: its queries under its own title. */
const Glycines: StructFeature = {
  id: 'glycines',
  title: 'Glycine finder',
  targets: {
    keywords: [
      {
        name: 'glycine-residues',
        description: 'Glycine residues',
        expression: MS.struct.generator.atomGroups({
          'residue-test': MS.core.rel.eq([MS.ammp('label_comp_id'), 'GLY']),
        }) as ScriptExpression,
      },
    ],
  },
};

const atomGroups = (comp: string) =>
  MS.struct.generator.atomGroups({
    'residue-test': MS.core.rel.eq([MS.ammp('label_comp_id'), comp]),
  }) as ScriptExpression;

/** A part whose keyword names a query key refuses: one made from it; one that makes a key another has: said, left out. */
const Shouty: StructFeature = {
  id: 'shouty',
  title: 'Shouty names',
  targets: {
    keywords: [
      { name: 'Proline_Only', description: 'Proline residues', expression: atomGroups('PRO') },
      { name: 'Glycine Residues', description: 'Glycine residues again', expression: atomGroups('GLY') },
    ],
  },
};

/** A residue whose author component id (HIS) differs from its label one (MSE), then two alanines. */
const authCif = `data_AUTH
_entry.id AUTH
loop_
_entity.id
_entity.type
1 polymer
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.auth_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.auth_asym_id
_atom_site.auth_seq_id
_atom_site.pdbx_PDB_model_num
ATOM 1 N N MSE HIS A 1 1 0.0 0.0 0.0 A 1 1
ATOM 2 C CA MSE HIS A 1 1 1.5 0.0 0.0 A 1 1
ATOM 3 C CA ALA ALA A 1 2 5.3 0.0 0.0 A 2 1
ATOM 4 C CA ALA ALA A 1 3 9.1 0.0 0.0 A 3 1
`;

let p: SceneTestPlugin;
beforeAll(async () => {
  p = await sceneTestPlugin({ features: [...sceneFeatures(), Selection, Volume, Glycines, Shouty] });
  await load1cbs(p.engine);
  await p.settle();
});
afterAll(() => p.dispose());

const commands = () => p.plugin.commands;
const summary = () => p.models.selection.summary.value;
const inGroup = (group: string) =>
  commands()
    .children(group)
    .commands.map((m) => m.command.id);

describe('the selection’s queries', () => {
  it('v5’s categories under Select: the keywords by kind, amino acids, nucleotides, elements present, a part’s', () => {
    commands().children(undefined);
    expect(commands().get('selection.set.keyword.water')?.title).toBe('Select water');
    const groups = new Map(commands().groups.value.map((g) => [g.id, g]));
    for (const [id, title] of [
      ['select.type', 'Type'],
      ['select.structure', 'Structure'],
      ['select.rings', 'Rings and bridges'],
      ['select.amino-acid', 'Amino acid'],
      ['select.nucleotide', 'Nucleotide'],
      ['select.element', 'Element'],
      ['select.manipulate', 'Manipulate'],
      ['select.part.glycines', 'Glycine finder'],
    ])
      expect(groups.get(id)).toMatchObject({ title, parent: 'select' });
    expect(inGroup('select.type')).toEqual(
      expect.arrayContaining(['selection.set.keyword.polymer', 'selection.set.keyword.ligand']),
    );
    expect(inGroup('select.structure')).toContain('selection.set.keyword.helix');
    expect(inGroup('select.rings')).toEqual(
      expect.arrayContaining(['selection.set.keyword.aromatic-ring', 'selection.set.keyword.disulfide-bridge']),
    );
    expect(inGroup('select.manipulate')).toEqual(
      expect.arrayContaining(['selection.set.keyword.surroundings', 'selection.set.keyword.whole-residues']),
    );
    expect(inGroup('select.amino-acid')).toHaveLength(23);
    expect(commands().get('selection.set.residue.HIS')?.title).toBe('Select histidine (HIS)');
    expect(commands().get('selection.set.residue.A')?.title).toBe('Select adenosine (A, DA)');
    // the elements 1CBS holds, by name
    expect(inGroup('select.element').sort()).toEqual(
      ['C', 'N', 'O', 'S'].map((e) => `selection.set.element.${e}`).sort(),
    );
    expect(commands().get('selection.set.element.S')?.title).toBe('Select sulfur (S)');
    expect(inGroup('select.part.glycines')).toEqual(['selection.set.keyword.glycine-residues']);
    // Select all is the selection's own command, not a query
    expect(commands().get('selection.set.keyword.all')).toBeUndefined();
  });

  it('each runs `selection.set` with the shared Mode: Replace by default, Add or Subtract as given', async () => {
    await p.run('selection.clear');
    expect(await commands().run('selection.set.keyword.ligand')).toMatchObject({ ok: true });
    expect(summary().count.atoms).toBe(22);
    expect(await commands().run('selection.set.element.S', { op: 'add' })).toMatchObject({ ok: true });
    const withSulfur = summary().count.atoms;
    expect(withSulfur).toBeGreaterThan(22);
    expect(await commands().run('selection.set.element.S', { op: 'remove' })).toMatchObject({ ok: true });
    expect(summary().count.atoms).toBe(22);
    expect(await commands().run('selection.set.keyword.glycine-residues')).toMatchObject({ ok: true });
    expect(summary().label).toMatch(/residues$/);
  });

  it('a residue no structure holds is greyed with why; a query of the selection while nothing is selected', async () => {
    await p.run('selection.clear');
    const sec = await commands().run('selection.set.residue.SEC');
    expect(sec).toMatchObject({ ok: false, message: 'None in the loaded structures' });
    const around = await commands().run('selection.set.keyword.surroundings');
    expect(around).toMatchObject({ ok: false, message: 'Select something first: it reads the selection' });
    await p.run('selection.set', { target: 'ligand' });
    expect(await commands().run('selection.set.keyword.surroundings')).toMatchObject({ ok: true });
    expect(summary().count.atoms).toBeGreaterThan(22);
    expect(await commands().run('selection.set.residue.ALA')).toMatchObject({ ok: true });
    expect(summary().label).toMatch(/^A \d+/);
  });

  it('a query of the selection reads atoms: a volume’s cells only are greyed with why', async () => {
    const r = await p.plugin.api.data.loadVolume({ file: ccp4Map('blob.ccp4') } as never);
    expect(r.ok).toBe(true);
    await p.settle();
    const node = (r as { value: LoadResult }).value.made.find((m) => m.kind === 'volume')!.ref;
    try {
      await p.run('selection.clear');
      await p.run('selection.set', { part: { node, cells: [[0, 3]] } });
      expect(summary().empty).toBe(false);
      expect(summary().count.atoms).toBe(0);
      const around = await commands().run('selection.set.keyword.surroundings');
      expect(around).toMatchObject({ ok: false, message: 'Select atoms first (the selection is 4 volume cells)' });
    } finally {
      await p.run('selection.clear');
      await p.run('scene.remove', { ref: node }).catch(() => undefined);
    }
  });

  it('a residue query and its check read one side: the author component id', async () => {
    const { structure } = await load1cbs(p.engine, 'auth', authCif);
    await p.settle();
    try {
      await p.run('selection.clear');
      expect(await commands().run('selection.set.residue.HIS')).toMatchObject({ ok: true });
      expect(summary().count.atoms).toBe(2);
    } finally {
      await p.run('structure.remove', { structure });
    }
  });

  it('a keyword name a key refuses makes one; a second of one key is said once and left out', async () => {
    commands().children(undefined);
    expect(commands().get('selection.set.keyword.proline-only')?.title).toBe('Select proline residues');
    expect(inGroup('select.part.shouty')).toEqual(['selection.set.keyword.proline-only']);
    const said = () => p.models.log.entries.value.filter((e) => e.code === 'struct.selection.query-key-taken');
    expect(said()).toHaveLength(1);
    expect(said()[0].text).toContain('"Glycine Residues"');
  });

  it('a keyword registered later reaches the menu (under More) when the set is made again', async () => {
    const late: TargetKeyword = { name: 'late-keyword', description: 'Late atoms', expression: atomGroups('ALA') };
    const keywords = p.plugin.targets.keywords as TargetKeyword[];
    keywords.push(late);
    try {
      // the scene changes: the set made again on the next read
      const { structure } = await load1cbs(p.engine, 'again');
      await p.run('structure.remove', { structure });
      commands().children(undefined);
      expect(commands().get('selection.set.keyword.late-keyword')?.group).toBe('select.part.more');
      // the key taken before is still said once
      expect(p.models.log.entries.value.filter((e) => e.code === 'struct.selection.query-key-taken')).toHaveLength(1);
    } finally {
      keywords.splice(keywords.indexOf(late), 1);
    }
  });
});
