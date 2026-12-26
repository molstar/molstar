/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// PDBe's Struct* plugin part (the package's `_spec`, Plugin part; plugin › Extensions › Lazy): a stub that declares
// the structure quality report's theme (listed where it applies, a pick loads the part), its hover line and the reads
// of the preferred assembly and the domains; the engine part (the property, the theme, the reads) is a chunk loaded at
// the first use.

import { Model } from '@molstar/model/model/structure/model';
import type { LazyStructExtension } from '@molstar/struct-plugin';
import { PDBeCommandIds as Ids, PDBeId, QualityLabelId, QualityThemeName, QualityTrackId } from './struct/types.js';

export {
  type DomainRow,
  PDBeApi,
  PDBeCommandIds,
  PDBeId,
  type PreferredAssembly,
  QualityLabelId,
  QualityThemeName,
  QualityTrackId,
  type StructureArgs,
} from './struct/types.js';

const category = 'PDBe';

/** PDBe (the structure quality report, the preferred assembly, the domains), lazy: compose it in `extensions`. */
export const PDBe: LazyStructExtension = {
  id: PDBeId,
  title: 'PDBe',
  stub: {
    commands: [
      { id: Ids.preferredAssembly, title: 'Get the preferred assembly (PDBe)', category, effect: 'read' },
      { id: Ids.domains, title: 'Get the domains (PDBe)', category, effect: 'read' },
    ],
    // v5's `isApplicable`: a model of a PDB entry (the report is fetched for its id when the theme is applied)
    themes: [
      {
        name: QualityThemeName,
        label: 'Structure Quality Report',
        category: 'Validation',
        applies: (s) => s.models.some((m) => Model.hasPdbId(m)),
      },
    ],
    labels: [{ id: QualityLabelId, priority: 5 }],
    // added by the person: its report is PDBe's, asked for the entry (or the file's own)
    sequenceTracks: [
      {
        id: QualityTrackId,
        label: 'Quality issues',
        applies: ({ data }) => !!data?.models.some((m) => Model.hasPdbId(m)) || 'For an entry of the PDB',
      },
    ],
  },
  load: () => import('./struct/plugin.js').then((m) => m.PDBeLoaded),
};
