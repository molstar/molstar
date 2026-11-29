/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Model Archive's Struct* plugin part (the package's `_spec`, Plugin part; plugin › Extensions › Lazy): a stub that
// declares the commands (`pae.fetch`, `pae.show`, `pae.set-strips`) and the confidence track; the engine part (the
// quality property, the confidence and QMEAN themes, the automatic preset, the PAE model and its reads) is a chunk
// loaded at the first use.

import type { LazyStructExtension } from '@molstar/struct-plugin';
import { ConfidenceTrackId, ModelArchiveId, PaeCommandIds as Ids } from './struct/types.js';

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

const category = 'Model quality';

/** Model Archive (quality and the PAE), lazy: compose it in `extensions` (its viewer part is `ModelArchiveViews`). */
export const ModelArchive: LazyStructExtension = {
  id: ModelArchiveId,
  title: 'Model quality',
  stub: {
    commands: [
      { id: Ids.fetch, title: 'Fetch the PAE', category, effect: 'read' },
      { id: Ids.show, title: 'Open the PAE plot', category, effect: 'view' },
      { id: Ids.setStrips, title: 'PAE confidence strips', category, effect: 'view' },
    ],
    sequenceTracks: [{ id: ConfidenceTrackId, label: 'Confidence' }],
  },
  load: () => import('./struct/plugin.js').then((m) => m.ModelArchiveLoaded),
};
