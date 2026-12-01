/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// SB NCBR's Struct* plugin part (the package's `_spec`, Plugin part; plugin › Extensions › Lazy): a stub that declares
// the partial charges' color theme (listed where the file carries charges, a pick loads the part), v5's preset, the
// hover line and the charge set's commands; the engine part (the property, the theme) is a chunk loaded at the first
// use.

import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { MmcifFormat } from '@molstar/model/formats/structure/mmcif';
import type { Structure } from '@molstar/model/model/structure/structure';
import type { LazyStructExtension } from '@molstar/struct-plugin';
import { autoPreset, CommonPresetParams } from '@molstar/struct-plugin/features/look/presets';
import { ChargeLabelId, ChargeThemeName, carriesCharges, SbNcbrCommandIds as Ids, SbNcbrId } from './struct/types.js';

export {
  type ChargeSet,
  ChargeCategories,
  ChargeLabelId,
  ChargeThemeName,
  carriesCharges,
  SbNcbrCommandIds,
  SbNcbrId,
  type SetChargeSetArgs,
  type StructureArgs,
} from './struct/types.js';

const category = 'Partial charges';

/** v5's `isApplicable`, cheaply: a model whose mmCIF carries the partial charges. */
const charged = (s: Structure) =>
  s.models.some((m) => MmcifFormat.is(m.sourceData) && carriesCharges(m.sourceData.data.frame.categoryNames));

let auto: ReturnType<typeof autoPreset> | undefined;

/** SB NCBR (partial charges), lazy: compose it in `extensions`. */
export const SbNcbr: LazyStructExtension = {
  id: SbNcbrId,
  title: 'SB NCBR',
  stub: {
    commands: [
      { id: Ids.chargeSets, title: 'List the charge sets', category, effect: 'read' },
      { id: Ids.setChargeSet, title: 'Set the charge set', category, effect: 'commit' },
    ],
    themes: [{ name: ChargeThemeName, label: 'SB NCBR Partial Charges', category: 'Atom Property', applies: charged }],
    // v5's preset: the automatic look colored by the charges
    presets: [
      {
        id: 'ext:sb-ncbr-partial-charges',
        aliases: ['sb-ncbr-partial-charges-preset'],
        kind: 'representation',
        title: 'SB NCBR Partial Charges',
        group: 'Annotation',
        description: 'Color atoms and residues based on their partial charge.',
        params: () => CommonPresetParams,
        applies: (f) => carriesCharges(f.categories) || 'For a file that carries partial charges',
        choose: (f, v: PD.Values<typeof CommonPresetParams>) => {
          auto ??= autoPreset(() => ({ gapRatio: 3, qualityTheme: undefined }));
          return auto.choose!(f, { ...v, theme: { ...v.theme, global: ChargeThemeName, focus: ChargeThemeName } });
        },
      },
    ],
    labels: [{ id: ChargeLabelId, priority: 5 }],
  },
  load: () => import('./struct/plugin.js').then((m) => m.SbNcbrLoaded),
};
