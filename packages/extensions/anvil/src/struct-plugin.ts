/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// ANVIL's Struct* plugin part (the package's `_spec`, Plugin part; plugin › Extensions › Lazy): a stub that declares
// the commands (`anvil.compute`, `.show`, `.hide`, `.remove`, `.look`, `.fit`, `.info`, `.select-embedded`, `.set`), the membrane's session
// kind and v5's preset; the engine part (the property and its query symbol, the membrane's representation and scene
// kind, the model) is a chunk loaded at the first use.

import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { type LazyStructExtension, autoPreset, CommonPresetParams } from '@molstar/struct-plugin';
import {
  AnvilCommandIds as Ids,
  AnvilId,
  MembranePropertyName,
  MembraneSessionKind,
  MembraneTrackId,
  MinProteinLength,
  ShowMembraneFirst,
} from './struct/types.js';

export {
  AnvilCommandIds,
  AnvilId,
  type FitArgs,
  type LookArgs,
  type MembraneInfo,
  MembraneKind,
  type MembraneModel,
  type MembraneRow,
  MembraneSessionKind,
  MembraneTrackId,
  MinProteinLength,
  type SetArgs,
  type ShowArgs,
  type StructureArgs,
} from './struct/types.js';

const category = 'Membrane';
let auto: ReturnType<typeof autoPreset> | undefined;

/** ANVIL (membrane orientation), lazy: compose it in `extensions` (its viewer part is `AnvilViews`). */
export const Anvil: LazyStructExtension = {
  id: AnvilId,
  title: 'Membrane orientation',
  stub: {
    commands: [
      { id: Ids.compute, title: 'Compute the membrane', category, effect: 'read' },
      { id: Ids.show, title: 'Show the membrane', category, effect: 'commit' },
      { id: Ids.hide, title: 'Hide the membrane', category, effect: 'commit' },
      { id: Ids.remove, title: 'Remove the membrane', category, effect: 'commit' },
      { id: Ids.look, title: 'Set how the membrane looks', category, effect: 'commit' },
      { id: Ids.fit, title: 'Fit the membrane', category, effect: 'commit' },
      { id: Ids.info, title: 'Describe the membrane', category, effect: 'read' },
      { id: Ids.selectEmbedded, title: 'Select residues embedded in the membrane', category, effect: 'view' },
      { id: Ids.set, title: 'Set the membrane', category, effect: 'commit' },
    ],
    // offered while the membrane is shown (the loaded part's answer): none is before the part is in
    sequenceTracks: [{ id: MembraneTrackId, label: 'Membrane', applies: () => ShowMembraneFirst }],
    session: { kinds: [MembraneSessionKind], properties: [MembranePropertyName] },
    // v5's "Membrane Orientation" representation preset: the automatic look colored by hydrophobicity, then through
    // the lazy part (its first run loads it) the membrane placed and shown, one step
    presets: [
      {
        id: 'ext:anvil-membrane',
        aliases: ['preset-membrane-orientation'],
        kind: 'representation',
        title: 'Membrane Orientation',
        group: 'Annotation',
        description: 'Shows orientation of membrane layers. Data calculated with ANVIL algorithm.',
        params: () => CommonPresetParams,
        // v5's `isApplicable`: atomic, with a protein chain of 15 residues or more (shorter peptides fail)
        applies: (f) =>
          (!f.coarse && f.polymerLengths.protein >= MinProteinLength) ||
          `For atomic protein chains of ${MinProteinLength} residues or more`,
        choose: (f, v: PD.Values<typeof CommonPresetParams>) => {
          auto ??= autoPreset(() => ({ gapRatio: 3, qualityTheme: undefined }));
          return auto.choose!(f, { ...v, theme: { ...v.theme, global: 'hydrophobicity', focus: 'hydrophobicity' } });
        },
        after: async (structure, _v, run) => void (await run(Ids.show, { structure })),
      },
    ],
  },
  load: () => import('./struct/plugin.js').then((m) => m.AnvilLoaded),
};
