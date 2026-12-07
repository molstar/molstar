/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The selection's queries in the command menu (plugin › Commands › Generated, the selection's queries): v5's queries
// by category under Select, each running `selection.set` with the group's shared Mode; a residue no structure holds
// greyed with why, a query of the selection greyed while nothing is selected; a part's keywords under its title.

import { MolScriptBuilder as MS } from '@molstar/query-language/language/builder';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { Selection } from '../../features/selection/index.js';
import { load1cbs, type SceneTestPlugin, sceneFeatures, sceneTestPlugin } from '../../models/_test/scene-fixture.js';
import type { ScriptExpression } from '../../selection/types.js';
import type { StructFeature } from '../../spec.js';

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

let p: SceneTestPlugin;
beforeAll(async () => {
  p = await sceneTestPlugin({ features: [...sceneFeatures(), Selection, Glycines] });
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
});
