/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Zenodo's Struct* plugin part (the package's `_spec`, Plugin part; plugin › Extensions › Lazy): a stub that declares
// `zenodo.list` (a record's files: a read) and `zenodo.load` (one of them, through the plugin's own loads); their code is
// a chunk loaded at the first use.

import type { LazyStructExtension } from '@molstar/struct-plugin';
import { ZenodoCommandIds as Ids, ZenodoId } from './struct/types.js';

export {
  type ListArgs,
  type LoadArgs,
  recordIdOf,
  ZenodoCommandIds,
  type ZenodoFile,
  type ZenodoFileKind,
  ZenodoId,
  type ZenodoListing,
  ZenodoRecordsApi,
  ZenodoSectionId,
  type ZenodoSource,
} from './struct/types.js';

const category = 'Zenodo';

/** Zenodo, lazy: compose it in `extensions` (its viewer part is `ZenodoViews`: Home's Zenodo section). */
export const Zenodo: LazyStructExtension = {
  id: ZenodoId,
  title: 'Zenodo',
  stub: {
    commands: [
      { id: Ids.list, title: 'List a Zenodo record’s files', category, effect: 'read' },
      { id: Ids.load, title: 'Load a file from Zenodo', category, effect: 'commit' },
    ],
  },
  load: () => import('./struct/plugin.js').then((m) => m.ZenodoLoaded),
};
