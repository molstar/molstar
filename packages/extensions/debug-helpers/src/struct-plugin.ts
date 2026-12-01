/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Debug helpers' Struct* plugin part (the package's `_spec`, Plugin part; plugin › Extensions › Lazy): a stub that
// declares `debug-helpers.set`; the helpers (a chunk with the engine's graphics) load at the first use, which the
// Settings section's mount makes (its view `chunkView`: nothing loads while Settings is not opened over it).

import type { LazyStructExtension } from '@molstar/struct-plugin';
import { DebugCommandIds as Ids, DebugHelpersId } from './struct/ids.js';

export { DebugCommandIds, DebugHelpersId } from './struct/ids.js';

/** Debug helpers, lazy: compose it in `extensions` (its viewer part is `DebugHelpersViews`). */
export const DebugHelpers: LazyStructExtension = {
  id: DebugHelpersId,
  title: 'Debug helpers',
  stub: {
    commands: [{ id: Ids.set, title: 'Debug helpers', category: 'Debug', effect: 'view' }],
  },
  load: () => import('./struct/plugin.js').then((m) => m.DebugHelpersLoaded),
};
