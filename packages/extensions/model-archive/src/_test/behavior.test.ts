/**
 * Copyright (c) 2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { PluginContext } from '@molstar/engine/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { PluginSpec } from '@molstar/engine/spec';
import { ModelFromTrajectory } from '@molstar/engine/state/transforms/structure/hierarchy';
import { type Structure, StructureElement } from '@molstar/model/model/structure';
import { sphereCif } from '@molstar/struct-plugin/testing-cifs';
import { MAQualityAssessment } from '../quality-assessment/behavior.js';

// v5's behavior (the classic UI's): the query of confident residues and the hover line, where another model of the file
// is shown than the one the scores were attached to.

const Scores = [
  [95, 80, 60, 40],
  [40, 60, 65, 95],
];

const loop = (category: string, fields: string, rows: string[]) => [
  'loop_',
  ...fields.split(' ').map((f) => `_${category}.${f}`),
  ...rows,
];
/** A ModelCIF of two models of a CA a residue. */
const TwoModels = [
  'data_TEST',
  ...loop('entity', 'id type', ['1 polymer']),
  ...loop('ma_qa_metric', 'id name type mode', ['1 pLDDT pLDDT local']),
  ...loop(
    'atom_site',
    'group_PDB id type_symbol label_atom_id label_comp_id label_asym_id label_entity_id label_seq_id Cartn_x Cartn_y Cartn_z auth_seq_id auth_asym_id pdbx_PDB_model_num',
    Scores.flatMap((scores, m) =>
      scores.map((_, i) => `ATOM ${4 * m + i + 1} C CA ALA A 1 ${i + 1} ${i * 3.8} 0.0 0.0 ${i + 1} A ${m + 1}`),
    ),
  ),
  ...loop(
    'ma_qa_metric_local',
    'ordinal_id model_id label_asym_id label_seq_id label_comp_id metric_id metric_value',
    Scores.flatMap((scores, m) => scores.map((s, i) => `${4 * m + i + 1} ${m + 1} A ${i + 1} ALA 1 ${s}`)),
  ),
  '',
].join('\n');

let plugin: PluginContext | undefined;
afterEach(() => {
  plugin?.dispose();
  plugin = undefined;
});

/** The hover line of `loci`, of every provider. */
const labelOf = (p: PluginContext, loci: StructureElement.Loci) =>
  p.managers.lociLabels.providers.map((provider) => provider.label(loci)).join(' ');

async function load(data: string) {
  const spec = DefaultPluginSpec();
  plugin = new PluginContext({
    ...spec,
    behaviors: [...spec.behaviors, PluginSpec.Behavior(MAQualityAssessment)],
  });
  await plugin.init();
  const { structure: builder } = plugin.builders;
  const raw = await plugin.builders.data.rawData({ data });
  const model = await builder.createModel(await builder.parseTrajectory(raw, 'mmcif'));
  const structure = await builder.createStructure(model, { name: 'model', params: {} });
  // nothing read yet, nothing said
  const whole = plugin.state.data.cells.get(structure.ref)!.obj!.data as Structure;
  expect(labelOf(plugin, StructureElement.Loci.all(whole))).not.toContain('pLDDT');
  const query = plugin.query.structure.registry.list.find((q) => q.label.startsWith('Confident pLDDT'))!;
  const component = await builder.tryCreateComponentFromSelection(structure, query, 'confident');
  return { plugin, model, structure, component: component! };
}

describe('the quality assessment’s behavior', () => {
  it('another model of the file: its own confident residues and hover line', async () => {
    const { plugin: p, model, structure, component } = await load(TwoModels);
    const shown = () => {
      const all = p.state.data.cells.get(structure.ref)!.obj!.data as Structure;
      const confident = p.state.data.cells.get(component.ref)!.obj!.data as Structure;
      return {
        confident: confident.units.flatMap((u) => Array.from(u.elements)),
        label: labelOf(p, StructureElement.Loci.all(all)),
      };
    };
    const average = (m: number) => (Scores[m].reduce((a, b) => a + b) / 4).toFixed(2);
    expect(shown()).toEqual({ confident: [0, 1], label: expect.stringContaining(average(0)) });
    await p
      .build()
      .to(model.ref)
      .update(ModelFromTrajectory, () => ({ modelIndex: 1 }))
      .commit();
    expect(shown()).toEqual({ confident: [3], label: expect.stringContaining(average(1)) });
  });

  it('no hover line of a residue without a score', async () => {
    const water = `$&\nHETATM 9 O O HOH B 2 . 30.0 0.0 0.0 9 A 1`;
    const { plugin: p, structure } = await load(
      TwoModels.replace('1 polymer', '1 polymer\n2 water').replace(/^ATOM 4 .*$/m, water),
    );
    const data = p.state.data.cells.get(structure.ref)!.obj!.data as Structure;
    const labels = data.units.map((unit) => labelOf(p, StructureElement.Loci(data, [{ unit, indices: [0] as never }])));
    expect(labels.map((l) => l.includes('pLDDT'))).toEqual([true, false]);
    // beside scored ones it is not counted
    expect(labelOf(p, StructureElement.Loci.all(data))).toContain('4 Residues avg.');
  });

  it('no hover line of a coarse element', async () => {
    const one = TwoModels.replace(/^ATOM .* 2$\n/gm, '');
    const { plugin: p, structure } = await load(one + sphereCif);
    const data = p.state.data.cells.get(structure.ref)!.obj!.data as Structure;
    const labels = data.units.map((unit) => labelOf(p, StructureElement.Loci(data, [{ unit, indices: [0] as never }])));
    expect(labels).toHaveLength(2);
    expect(labels.map((l) => l.includes('pLDDT'))).toEqual([true, false]);
  });
});
