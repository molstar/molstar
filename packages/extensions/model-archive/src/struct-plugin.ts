/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Model Archive's Struct* plugin part (the package's `_spec`, Plugin part; plugin › Extensions › Lazy): a stub that
// declares the commands (`pae.fetch`, `pae.show`, `pae.set-strips`) and the confidence track; the engine part (the
// quality property, the confidence and QMEAN themes, the automatic preset, the PAE model and its reads) is a chunk
// loaded at the first use.

import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { LazyStructExtension } from '@molstar/struct-plugin';
import { autoPreset, CommonPresetParams } from '@molstar/struct-plugin/features/look/presets';
import { hasConfidenceScore } from '@molstar/struct-plugin/models/look-facts';
import { MolScriptBuilder as MS } from '@molstar/query-language/language/builder';
import { Expression } from '@molstar/query-language/language/expression';
import type { TargetKeyword } from '@molstar/struct-plugin/selection/types';
import { PaeListing } from './struct/listing.js';
import {
  ConfidenceTrackId,
  ModelArchiveId,
  PaeCommandIds as Ids,
  QualityLabelId,
  QualitySymbols,
} from './struct/types.js';

export {
  ConfidenceTrackId,
  type FetchArgs,
  ModelArchiveId,
  PaeCommandIds,
  type PaeMatrix,
  type PaeModel,
  PaePlaceIds,
  type PaeResidue,
  type PaeRow,
  type PaeService,
  type PaeShown,
  paeModelOf,
  type SetStripsArgs,
  type ShowArgs,
} from './struct/types.js';

/** v5's selection query "Confident pLDDT (> 70)": whole residues above 70 (the loaded part's symbol). */
const ConfidentPlddt: TargetKeyword = {
  name: 'confident-plddt',
  description: 'Residues with a pLDDT above 70 (confident)',
  expression: MS.struct.modifier.wholeResidues([
    MS.struct.generator.atomGroups({
      'residue-test': MS.core.rel.gr([Expression.Apply(Expression.Symbol(QualitySymbols.plddt)), 70]),
    }),
  ]) as unknown as TargetKeyword['expression'],
};

const category = 'Model quality';
const quality = 'Validation';
const QualityPresets = [
  ['plddt', 'pLDDT', 'plddt-confidence'],
  ['qmean', 'QMEAN', 'qmean-score'],
] as const;
let auto: ReturnType<typeof autoPreset> | undefined;

/**
 * Model Archive (quality and the PAE), lazy: compose it in `extensions` (its viewer part is `ModelArchiveViews`). The
 * stub lists what the start must know (the package's `_spec`, Two entries): commands, the `pae` area, the quality
 * themes, v5's two presets, the hover line, the "Confident pLDDT" keyword and the confidence track.
 */
export const ModelArchive: LazyStructExtension = {
  id: ModelArchiveId,
  title: 'Model quality',
  stub: {
    commands: [
      { id: Ids.fetch, title: 'Fetch the PAE', category, effect: 'read', ...PaeListing.fetch },
      { id: Ids.show, title: 'Open the PAE plot', category, effect: 'view', ...PaeListing.show },
      { id: Ids.setStrips, title: 'PAE confidence strips', category, effect: 'view' },
    ],
    areas: ['pae'],
    themes: [
      { name: 'plddt-confidence', label: 'pLDDT Confidence', category: quality },
      { name: 'qmean-score', label: 'QMEAN Score', category: quality },
    ],
    // v5's "Quality Assessment (pLDDT)" and "(QMEAN)": the automatic choice colored by the score
    presets: QualityPresets.map(([id, name, theme]) => ({
      // the `ext:` form (the Preset group's rows take no dots); the id of slice-3's sessions kept as an alias
      id: `ext:model-archive-${id}`,
      aliases: [`model-archive.preset.${id}`],
      kind: 'representation' as const,
      title: `Quality Assessment (${name})`,
      group: 'Annotation',
      params: () => CommonPresetParams,
      applies: (f) => f.hasConfidence,
      choose: (f, v: PD.Values<typeof CommonPresetParams>) => {
        auto ??= autoPreset(() => ({ gapRatio: 3, qualityTheme: undefined }));
        return auto.choose!(f, { ...v, theme: { ...v.theme, global: theme } });
      },
    })),
    labels: [{ id: QualityLabelId, priority: 5 }],
    keywords: [ConfidentPlddt],
    sequenceTracks: [{ id: ConfidenceTrackId, label: 'Confidence', auto: hasConfidenceScore }],
  },
  load: () => import('./struct/plugin.js').then((m) => m.ModelArchiveLoaded),
};
