/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author tlmreact
 */

import { describe, expect, it } from 'vitest';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { DefaultAssetManager } from '@molstar/core/util/assets';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CIF } from '@molstar/io/reader/cif';
import { trajectoryFromMmCIF } from '@molstar/model/formats/structure/mmcif';
import { Structure, StructureElement } from '@molstar/model/model/structure';
import { plddtColor } from '../quality-assessment/plddt-bands.js';
import { QualityAssessmentProvider } from '../quality-assessment/prop.js';
import { PLDDTConfidenceColorThemeProvider } from '../quality-assessment/color/plddt.js';

// A residue in each band (very high, confident, low, very low), the B-factor 0 so a score read from it would be Very
// low everywhere.
const Scores = [95, 80, 60, 40];

/** A model of one CA a residue, its pLDDT a local metric of `type`, the scores divided by `divisor`. */
function cif(type: string, divisor: number) {
  const atoms = Scores.map(
    (_, i) => `ATOM ${i + 1} C CA ALA A 1 ${i + 1} ${(i * 3.8).toFixed(1)} 0.0 0.0 0 ${i + 1} A 1`,
  );
  const local = Scores.map((s, i) => `${i + 1} 1 A ${i + 1} ALA 1 ${s / divisor}`);
  return [
    'data_TEST',
    'loop_',
    '_entity.id',
    '_entity.type',
    '1 polymer',
    'loop_',
    ...['id', 'name', 'type', 'mode'].map((f) => `_ma_qa_metric.${f}`),
    `1 pLDDT '${type}' local`,
    'loop_',
    ...['group_PDB', 'id', 'type_symbol', 'label_atom_id', 'label_comp_id', 'label_asym_id', 'label_entity_id']
      .concat(['label_seq_id', 'Cartn_x', 'Cartn_y', 'Cartn_z', 'B_iso_or_equiv', 'auth_seq_id', 'auth_asym_id'])
      .concat(['pdbx_PDB_model_num'])
      .map((f) => `_atom_site.${f}`),
    ...atoms,
    'loop_',
    ...['ordinal_id', 'model_id', 'label_asym_id', 'label_seq_id', 'label_comp_id', 'metric_id', 'metric_value'].map(
      (f) => `_ma_qa_metric_local.${f}`,
    ),
    ...local,
    '',
  ].join('\n');
}

async function getStructure(type: string, divisor: number) {
  const parsed = await CIF.parseText(cif(type, divisor)).run();
  if (parsed.isError) throw new Error(parsed.message);
  const trajectory = await trajectoryFromMmCIF(parsed.result.blocks[0], parsed.result).run();
  const model = trajectory.representative;
  const context = { runtime: SyncRuntimeContext, assetManager: new DefaultAssetManager() };
  await QualityAssessmentProvider.attach(context, model, void 0, true);
  return Structure.ofModel(model);
}

/** The theme's color of each residue, with the metric chosen in its params or the provider's default values (none). */
function colorsOf(structure: Structure, props: 'params' | 'defaults') {
  const values =
    props === 'params'
      ? PD.getDefaultValues(PLDDTConfidenceColorThemeProvider.getParams({ structure }))
      : PLDDTConfidenceColorThemeProvider.defaultValues;
  const theme = PLDDTConfidenceColorThemeProvider.factory({ structure }, values);
  const location = StructureElement.Location.create(structure);
  const unit = structure.units[0];
  location.unit = unit;
  return Array.from(unit.elements, (e) => {
    location.element = e;
    return theme.color(location, false);
  });
}

const Expected = Scores.map((s) => Color(plddtColor(s)));

describe('pLDDT confidence colors', () => {
  it('a pLDDT in 0–100 is colored by its band', async () => {
    const structure = await getStructure('pLDDT', 1);
    expect(colorsOf(structure, 'params')).toEqual(Expected);
    expect(colorsOf(structure, 'defaults')).toEqual(Expected);
  });

  it('a pLDDT in [0, 1] is colored by the band of the same score in 0–100', async () => {
    const structure = await getStructure('pLDDT in [0,1]', 100);
    expect(colorsOf(structure, 'params')).toEqual(Expected);
    expect(colorsOf(structure, 'defaults')).toEqual(Expected);
  });

  it('a pLDDT in another domain is normalized to 0–100', async () => {
    const structure = await getStructure('pLDDT', 10);
    QualityAssessmentProvider.get(structure.models[0]).value!.default!.pLDDT!.domain = [0, 10];
    expect(colorsOf(structure, 'params')).toEqual(Expected);
    expect(colorsOf(structure, 'defaults')).toEqual(Expected);
  });
});
