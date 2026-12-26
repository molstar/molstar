/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// DNATCO's Struct* plugin part (the package's `_spec`, Plugin part; plugin › Extensions › Lazy): a stub that declares
// the NtC color themes (listed where the file carries NtC steps, a pick loads the part), v5's two presets (Confal
// Pyramids, NtC Tube) and the commands that show the views; the engine part (the properties, the representations and
// themes) is a chunk loaded at the first use.

import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { MmcifFormat } from '@molstar/model/formats/structure/mmcif';
import type { Structure } from '@molstar/model/model/structure/structure';
import {
  type LazyStructExtension,
  autoPreset,
  CommonPresetParams,
  type StructPreset,
  type StructureFacts,
} from '@molstar/struct-plugin';
import {
  carriesNtcSteps,
  DnatcoCommandIds as Ids,
  DnatcoId,
  type NtcKind,
  NtcLabelId,
  NtcTrackId,
  NtcViews,
} from './struct/types.js';

export {
  carriesNtcSteps,
  DnatcoCommandIds,
  DnatcoId,
  type HideArgs,
  NtcCategories,
  type NtcKind,
  NtcTrackId,
  NtcViews,
  type ShowArgs,
} from './struct/types.js';

const category = 'DNATCO';

/** v5's `isApplicable`, cheaply: a model whose mmCIF carries the NtC steps. */
const annotated = (s: Structure) =>
  s.models.some((m) => MmcifFormat.is(m.sourceData) && carriesNtcSteps(m.sourceData.data.frame.categoryNames));

/** The presets' facts: nucleic acids whose file carries the NtC steps (v5's `isApplicable`). */
const applies = (f: StructureFacts) =>
  (f.polymerLengths.nucleic > 0 && carriesNtcSteps(f.categories)) ||
  'For nucleic acids whose file carries DNATCO’s NtC steps';

let auto: ReturnType<typeof autoPreset> | undefined;

/** v5's presets: the automatic look, then the view on the nucleic acids (a component and its representation). */
function preset(kind: NtcKind, v5: string, description: string): StructPreset {
  return {
    id: `ext:dnatco-${NtcViews[kind].name}`,
    aliases: [v5],
    kind: 'representation',
    title: NtcViews[kind].label,
    group: 'Annotation',
    description,
    params: () => CommonPresetParams,
    applies,
    choose: (f, v: PD.Values<typeof CommonPresetParams>) => {
      auto ??= autoPreset(() => ({ gapRatio: 3, qualityTheme: undefined }));
      return auto.choose!(f, v);
    },
    after: async (structure, _v, run) => void (await run(Ids.show, { structure, kind })),
  };
}

/** DNATCO (NtC annotations), lazy: compose it in `extensions` (no viewer part: its themes and presets are pickers'). */
export const Dnatco: LazyStructExtension = {
  id: DnatcoId,
  title: 'DNATCO NtC annotations',
  stub: {
    commands: [
      { id: Ids.show, title: 'Show the NtC view', category, effect: 'commit' },
      { id: Ids.hide, title: 'Hide the NtC view', category, effect: 'commit' },
    ],
    themes: [
      { name: NtcViews.pyramids.name, label: 'Confal Pyramids', category: 'Residue Property', applies: annotated },
      { name: NtcViews.tube.name, label: 'NtC Tube', category: 'Residue Property', applies: annotated },
    ],
    presets: [
      preset(
        'pyramids',
        'preset-structure-representation-confal-pyramids',
        'Schematic depiction of conformer class and confal value.',
      ),
      preset('tube', 'preset-structure-representation-ntc-tube', 'NtC Tube'),
    ],
    labels: [{ id: NtcLabelId, priority: 5 }],
    sequenceTracks: [
      {
        id: NtcTrackId,
        label: 'NtC class',
        applies: ({ data }) => (!!data && annotated(data)) || 'For nucleic acids in a file annotated by DNATCO',
      },
    ],
  },
  load: () => import('./struct/plugin.js').then((m) => m.DnatcoLoaded),
};
