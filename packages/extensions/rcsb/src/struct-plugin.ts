/**
 * Copyright (c) 2026-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// RCSB's Struct* plugin part (the package's `_spec`, Plugin part; plugin › Extensions › Lazy): a stub that declares
// the validation report's three themes (listed where v5 applies them, a pick loads the part), v5's three presets, the
// hover lines, and the clashes' commands; the engine part (the property, the themes, the clashes representation, the
// query symbols) is a chunk loaded at the first use.

import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Model } from '@molstar/model/model/structure/model';
import type { Structure } from '@molstar/model/model/structure/structure';
import { type LazyStructExtension, autoPreset, CommonPresetParams, type StructPreset } from '@molstar/struct-plugin';
import {
  RcsbCommandIds as Ids,
  RcsbId,
  ValidationLabelId,
  ValidationThemes as Themes,
  ValidationTracks as Tracks,
} from './struct/types.js';

export {
  ClashesRepresentation,
  RcsbCommandIds,
  RcsbId,
  type StructureArgs,
  ValidationLabelId,
  ValidationThemes,
  ValidationTracks,
} from './struct/types.js';

const category = 'Validation';
const source = 'Data from wwPDB Validation Report, obtained via RCSB PDB.';

/** Where the themes apply: a model is a PDB entry, not integrative (v5's `ValidationReport.isApplicable`), and `is`. */
const applicable = (s: Structure, is: (m: Model) => boolean = () => true) =>
  s.models.some((m) => Model.hasPdbId(m) && !Model.isIntegrative(m) && is(m));

const withDensity = (s: Structure) => applicable(s, (m) => Model.isFromXray(m) && Model.probablyHasDensityMap(m));
const fromNmr = (s: Structure) => applicable(s, Model.isFromNmr);

let auto: ReturnType<typeof autoPreset> | undefined;

/** Where v5's presets apply (their `isApplicable`), by the facts: one model of a PDB entry, and its experiment. */
type Applies = NonNullable<StructPreset['applies']>;
const entry: Applies = (f) => (f.pdbEntry && f.models === 1) || 'For one model of a PDB entry';
const xrayWithMap: Applies = (f) =>
  entry(f) === true && f.experiment.xray && f.experiment.densityMap
    ? true
    : 'For one model of an X-ray PDB entry with a density map';
const nmr: Applies = (f) => (entry(f) === true && f.experiment.nmr) || 'For one model of an NMR PDB entry';

/** v5's presets: the automatic look colored by the theme, where v5's `isApplicable` holds. */
function preset(
  id: string,
  v5: string,
  title: string,
  theme: string,
  description: string,
  applies: Applies,
  after?: StructPreset['after'],
): StructPreset {
  return {
    id: `ext:${id}`,
    aliases: [v5],
    kind: 'representation',
    title,
    group: 'Annotation',
    description: `${description} ${source}`,
    params: () => CommonPresetParams,
    applies,
    choose: (f, v: PD.Values<typeof CommonPresetParams>) => {
      auto ??= autoPreset(() => ({ gapRatio: 3, qualityTheme: undefined }));
      return auto.choose!(f, { ...v, theme: { ...v.theme, global: theme, focus: theme } });
    },
    ...(after ? { after } : {}),
  };
}

/** RCSB (the validation report), lazy: compose it in `extensions`. */
export const Rcsb: LazyStructExtension = {
  id: RcsbId,
  title: 'RCSB validation report',
  stub: {
    commands: [
      { id: Ids.showClashes, title: 'Show the clashes (validation report)', category, effect: 'commit' },
      { id: Ids.selectClashes, title: 'Select residues with clashes', category, effect: 'view' },
    ],
    themes: [
      { name: Themes.geometryQuality, label: 'Geometry Quality', category, applies: (s) => applicable(s) },
      {
        name: Themes.densityFit,
        label: 'Density Fit',
        category,
        applies: withDensity,
      },
      {
        name: Themes.randomCoilIndex,
        label: 'Random Coil Index',
        category,
        applies: fromNmr,
      },
    ],
    presets: [
      // v5's: the geometry quality's coloring, and the clashes shown (their residues as ball and stick, the clashes)
      preset(
        'rcsb-geometry-quality',
        'preset-structure-representation-rcsb-validation-report-geometry-uality',
        'Validation Report (Geometry Quality)',
        Themes.geometryQuality,
        'Color structure based on geometry quality; show geometry clashes.',
        entry,
        async (structure, _v, run) => void (await run(Ids.showClashes, { structure })),
      ),
      preset(
        'rcsb-density-fit',
        'preset-structure-representation-rcsb-validation-report-density-fit',
        'Validation Report (Density Fit)',
        Themes.densityFit,
        'Color structure based on density fit.',
        xrayWithMap,
      ),
      preset(
        'rcsb-random-coil-index',
        'preset-structure-representation-rcsb-validation-report-random-coil-index',
        'Validation Report (Random Coil Index)',
        Themes.randomCoilIndex,
        'Color structure based on Random Coil Index.',
        nmr,
      ),
    ],
    labels: [{ id: ValidationLabelId, priority: 5 }],
    // where their themes apply; added by the person: the report is fetched for the entry
    sequenceTracks: [
      {
        id: Tracks.geometry,
        label: 'Geometry issues',
        applies: ({ data }) => (!!data && applicable(data)) || 'For an entry of the PDB',
      },
      {
        id: Tracks.densityFit,
        label: 'Density fit',
        applies: ({ data }) => (!!data && withDensity(data)) || 'For an X-ray entry of the PDB with a density map',
      },
      {
        id: Tracks.randomCoilIndex,
        label: 'Random coil index',
        applies: ({ data }) => (!!data && fromNmr(data)) || 'For an NMR entry of the PDB',
      },
    ],
  },
  load: () => import('./struct/plugin.js').then((m) => m.RcsbLoaded),
};
