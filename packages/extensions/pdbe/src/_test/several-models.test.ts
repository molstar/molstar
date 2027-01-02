/**
 * Copyright (c) 2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { ColorTheme, type LocationColor } from '@molstar/graphics/theme/color';
import { type Model, Structure, StructureElement } from '@molstar/model/model/structure';
import type { SequenceTrackContext } from '@molstar/struct-plugin/extension';
import { hemeCif, framesOf, modelsOfCif, recordingAssets, structureOfModels } from '@molstar/struct-plugin/testing';
import { withSecondModel } from '@molstar/struct-plugin/testing-cifs';
import {
  StructureQualityReportColorThemeProvider as Theme,
  ValidationColors,
} from '../structure-quality-report/color.js';
import { StructureQualityReport } from '../structure-quality-report/prop.js';
import { QualityTrack } from '../struct/track.js';

// A structure of several models, of one file or of several: each by its own part of its own entry's report.

const methionine = (model_id: number, ...outlier_types: string[]) => ({
  model_id,
  residues: [{ author_residue_number: 23, author_insertion_code: '', outlier_types }],
});
const Report = {
  '1tqn': {
    molecules: [
      {
        entity_id: 1,
        chains: [{ struct_asym_id: 'A', models: [methionine(1, 'clashes'), methionine(2, 'RSRZ', 'clashes')] }],
      },
    ],
  },
};

const entry = (id: string) => hemeCif().replace(/HEME/g, id);

describe('PDBe structure quality report, several models', () => {
  it('each by its own, of one file or of several, one download an entry', async () => {
    const assets = recordingAssets((url) => (url.endsWith('/1tqn') ? JSON.stringify(Report) : undefined));
    const context = { runtime: SyncRuntimeContext, assetManager: assets().manager };
    const of = [...(await modelsOfCif(withSecondModel(entry('1TQN')))), ...(await modelsOfCif(entry('2ABC')))];
    const structure = await structureOfModels(...of);
    await Theme.ensureCustomProperties!.attach(context, { structure });
    expect(assets.reads.filter((url) => url.endsWith('/1tqn'))).toHaveLength(1);

    const colors = (type: object) => {
      const color = Theme.factory({ structure }, { type } as never).color as LocationColor;
      return structure.models.map((m) => {
        const unit = structure.units.find((u) => u.model === m)!;
        return color(StructureElement.Location.create(structure, unit, unit.elements[0]), false);
      });
    };
    const [na, , one, two, issue] = ValidationColors;
    expect(colors({ name: 'issue-count', params: {} })).toEqual([one, two, na]);
    expect(colors({ name: 'specific-issue', params: { kind: 'RSRZ' } })).toEqual([na, issue, na]);
    // an issue of any of them can be chosen, the first model's first
    expect(StructureQualityReport.getIssueTypes(structure)).toEqual(['clashes', 'RSRZ']);
  });

  it('the track: drawn again for the report of any of them', async () => {
    const assets = recordingAssets((url) => (url.endsWith('/1tqn') ? JSON.stringify(Report) : undefined));
    const [[none], [known]] = [await modelsOfCif(hemeCif()), await modelsOfCif(entry('1TQN'))];
    const at = { structure: 's', data: await structureOfModels(none, known) } as SequenceTrackContext;
    const before = QualityTrack.version!(at);
    await QualityTrack.prepare!({ ...at, assets: assets().manager });
    expect(QualityTrack.version!(at)).not.toBe(before);
  });

  it('where any model is an entry of the PDB', async () => {
    const [[known], [none]] = [await modelsOfCif(entry('1TQN')), await modelsOfCif(hemeCif())];
    const applies = async (...models: Model[]) => Theme.isApplicable({ structure: await structureOfModels(...models) });
    expect([await applies(known, none), await applies(none, known), await applies(none)]).toEqual([true, true, false]);
  });

  /** The same report in the file itself. */
  const InFile = `_pdbe_structure_quality_report.updated_datetime_utc 2020-01-01
loop_
${[
  'id',
  'pdbx_PDB_model_num',
  'label_entity_id',
  'label_asym_id',
  'auth_seq_id',
  'pdbx_PDB_ins_code',
  'issue_type_group_id',
]
  .map((f) => `_pdbe_structure_quality_report_issues.${f}`)
  .join('\n')}
1 1 1 A 23 ? 1
2 2 1 A 23 ? 2
loop_
_pdbe_structure_quality_report_issue_types.group_id
_pdbe_structure_quality_report_issue_types.issue_type
1 clashes
2 RSRZ
2 clashes
`;
  it.each([
    ['PDBe', '', 1],
    ['the file', InFile, 0],
  ])('the frames that move a model: by its report, from %s, one theme', async (_, inFile, reads) => {
    const assets = recordingAssets((url) => (url.endsWith('/1tqn') ? JSON.stringify(Report) : undefined));
    const context = { runtime: SyncRuntimeContext, assetManager: assets().manager };
    const [, model] = await modelsOfCif(withSecondModel(entry('1TQN')) + inFile);
    const themes: ColorTheme<any>[] = [];
    // a frame's read first
    for (const m of [...framesOf(model), model]) {
      const structure = Structure.ofModel(m);
      await Theme.ensureCustomProperties!.attach(context, { structure });
      const theme = Theme.factory({ structure }, Theme.defaultValues) as ColorTheme<any>;
      const [unit] = structure.units;
      const at = StructureElement.Location.create(structure, unit, unit.elements[0]);
      expect(theme.color(at, false)).toBe(ValidationColors[3]);
      themes.push(theme);
    }
    expect(themes.map((t) => ColorTheme.areEqual(themes[0], t))).toEqual([true, true, true, true]);
    expect(assets.reads).toHaveLength(reads);
  });
});
