/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// SB NCBR's Struct* plugin part (the package's `_spec`, Plugin part; plugin › Extensions › Lazy): a stub that declares
// the partial charges' color theme (listed where the file carries charges, a pick loads the part), v5's two presets
// (partial charges, tunnels), the hover line, the charge set's commands, the tunnels' command and session kinds; the
// engine part (the property, the theme, the tunnels' shapes) is a chunk loaded at the first use.

import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { MmcifFormat } from '@molstar/model/formats/structure/mmcif';
import type { Structure } from '@molstar/model/model/structure/structure';
import { type LazyStructExtension, autoPreset, CommonPresetParams } from '@molstar/struct-plugin';
import {
  ChargeLabelId,
  ChargeTrackId,
  ChargePropertyName,
  ChargeThemeName,
  carriesCharges,
  SbNcbrCommandIds as Ids,
  SbNcbrId,
  TunnelSessionKinds,
} from './struct/types.js';

export {
  type ChargeSet,
  ChargeCategories,
  ChargeLabelId,
  ChargeTrackId,
  ChargeThemeName,
  carriesCharges,
  SbNcbrCommandIds,
  SbNcbrId,
  type SetChargeSetArgs,
  type StructureArgs,
  ChannelsDbUrl,
  type LoadedTunnels,
  type LoadTunnelsArgs,
  TunnelSessionKinds,
  TunnelsSectionId,
  ChargesSectionId,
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
      { id: Ids.loadTunnels, title: 'Load tunnels', category: 'Tunnels', effect: 'commit' },
    ],
    session: { kinds: TunnelSessionKinds, properties: [ChargePropertyName] },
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
      // v5's "Tunnels" preset: the automatic look, then the entry's tunnels from ChannelsDB (a failed read fails it)
      {
        id: 'ext:sb-ncbr-tunnels',
        aliases: ['sb-ncbr-preset-structure-tunnels'],
        kind: 'representation',
        title: 'Tunnels',
        group: 'Annotation',
        description: 'Shows Tunnels from ChannelsDB contained in the structure.',
        params: () => CommonPresetParams,
        applies: (f) => (f.pdbEntry && f.models === 1) || 'For one model of a PDB entry',
        choose: (f, v: PD.Values<typeof CommonPresetParams>) => {
          auto ??= autoPreset(() => ({ gapRatio: 3, qualityTheme: undefined }));
          return auto.choose!(f, v);
        },
        after: async (structure, _v, run) => void (await run(Ids.loadTunnels, { structure })),
      },
    ],
    labels: [{ id: ChargeLabelId, priority: 5 }],
    sequenceTracks: [
      {
        id: ChargeTrackId,
        label: 'Partial charge',
        applies: ({ data }) => (!!data && charged(data)) || 'For a file that carries partial charges',
      },
    ],
  },
  load: () => import('./struct/plugin.js').then((m) => m.SbNcbrLoaded),
};
