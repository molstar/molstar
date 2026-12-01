/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Kinemage's Struct* plugin part (the package's `_spec`, Plugin part; plugin › Extensions › Lazy): a stub that declares
// the `.kin` format (listed lazy: a file of it loads the part, EC-54) and its session kinds (a session holding a
// kinemage loads it, EC-140); the engine part (v5's reader, its transforms and
// shapes) is a chunk loaded at the first use. No viewer part yet: Home's Open files reads its format.

import type { LazyStructExtension } from '@molstar/struct-plugin';
import { KinemageId, KinemageSessionKinds, KinFormatInfo } from './struct/types.js';

export { KinemageId, KinemageSessionKinds, KinFormatInfo } from './struct/types.js';

/** Kinemage, lazy: compose it in `extensions`. */
export const Kinemage: LazyStructExtension = {
  id: KinemageId,
  title: 'Kinemage',
  stub: { formats: [KinFormatInfo], session: { kinds: KinemageSessionKinds } },
  load: () => import('./struct/plugin.js').then((m) => m.KinemageLoaded),
};
