/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Assembly symmetry's Struct* plugin part (the package's `_spec`, Plugin part; plugin › Extensions › Lazy): a stub that
// declares the commands (`assembly-symmetry.fetch`, `.show`, `.hide`, `.remove`, `.set`, `.set-axes`), the axes' session kind and
// v5's preset; the engine part (the fetch, the property, the axes and their scene kind, the cluster theme, the model)
// is a chunk loaded at the first use.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { type LazyStructExtension, autoPreset, CommonPresetParams } from '@molstar/struct-plugin';
import { AssemblySymmetryCommandIds as Ids, AssemblySymmetryId, type SymmetryInfo } from './struct/types.js';

export {
  type AssemblySymmetryModel,
  AssemblySymmetryCommandIds,
  AssemblySymmetryId,
  type FetchArgs,
  type HideArgs,
  AxesKind,
  type SetArgs,
  type SetAxesArgs,
  type ShowArgs,
  type SymmetryInfo,
  type SymmetryRow,
} from './struct/types.js';

/** The axes' transformer as a session kind (plugin › Session › Data): a session holding axes loads the extension. */
export const AxesSessionKind = 'assembly-symmetry-3d';

const category = 'Assembly symmetry';

/** v5's "Assembly Symmetry" preset's params: the common ones and its `ApplyColors` (the service is the engine's config). */
const PresetParams = {
  ...CommonPresetParams,
  colorByCluster: PD.Boolean(true, { label: 'Color by cluster' }),
};
let auto: ReturnType<typeof autoPreset> | undefined;

/** Assembly symmetry, lazy: compose it in `extensions` (its viewer part is `AssemblySymmetryViews`). */
export const AssemblySymmetry: LazyStructExtension = {
  id: AssemblySymmetryId,
  title: 'Assembly symmetry',
  stub: {
    commands: [
      {
        id: Ids.fetch,
        title: 'Fetch the assembly symmetry',
        category,
        effect: 'read',
      },
      {
        id: Ids.show,
        title: 'Show the symmetry axes',
        category,
        effect: 'commit',
      },
      {
        id: Ids.hide,
        title: 'Hide the symmetry axes',
        category,
        effect: 'commit',
      },
      {
        id: Ids.remove,
        title: 'Remove the symmetry axes',
        category,
        effect: 'commit',
      },
      {
        id: Ids.set,
        title: 'Set the assembly symmetry',
        category,
        effect: 'commit',
      },
      {
        id: Ids.setAxes,
        title: 'Set the symmetry axes',
        category,
        effect: 'commit',
      },
    ],
    session: { kinds: [AxesSessionKind] },
    // v5's "Assembly Symmetry" representation preset (the package's `_spec`, Plugin part): the automatic look, then
    // through the lazy part (its first run loads it) the axes of the first symmetry not C1 and, with Color by cluster,
    // the coloring by its clusters; C1 only keeps the look (v5's), a failed fetch fails the apply (one step)
    presets: [
      {
        id: 'ext:assembly-symmetry',
        kind: 'representation',
        title: 'Assembly Symmetry',
        group: 'Annotation',
        description:
          'Shows Assembly Symmetry axes and cage; colors structure according to assembly symmetry cluster membership. Data provided by RCSB PDB (calculated with BioJava) or by PDBe.',
        params: () => PresetParams,
        // the menu offers it where v5's `isApplicable` would, by the facts: one model of a PDB entry, two polymer
        // units or more; asked elsewhere (a load of several) it keeps the look there (`after` skips it)
        offered: (f) => (f.pdbEntry && f.polymerUnits >= 2) || 'For a PDB entry of two chains or more',
        choose: (f, v: PD.Values<typeof PresetParams>) => {
          auto ??= autoPreset(() => ({ gapRatio: 3, qualityTheme: undefined }));
          const { colorByCluster: _, ...common } = v;
          return auto.choose!(f, common);
        },
        // the symmetries fetched first (a read): C1 only keeps the look, as v5's
        after: async (structure, v: PD.Values<typeof PresetParams>, run) => {
          const r = await run(Ids.fetch, { structure, ifCovered: true });
          const list = r.ok ? (r.value as readonly SymmetryInfo[] | undefined) : undefined;
          if (!list?.some((x) => x.symbol !== 'C1')) return;
          await run(Ids.show, { structure });
          if (v.colorByCluster) await run(Ids.set, { structure, colorByCluster: true });
        },
      },
    ],
  },
  load: () => import('./struct/plugin.js').then((m) => m.AssemblySymmetryLoaded),
};
