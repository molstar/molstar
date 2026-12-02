/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Kinemage's Struct* plugin part (the package's `_spec`, Plugin part; plugin › Extensions › Lazy): a stub that declares
// the `.kin` format (listed lazy: a file of it loads the part, EC-54), its session kinds (a session holding a kinemage
// loads it, EC-140) and its commands (`kinemage.*`, the panel's: Commands); the engine part (v5's reader, its transforms
// and shapes, the model, the commands' code) is a chunk loaded at the first use. Its viewer part is `KinemageViews`.

import type { LazyStructExtension } from '@molstar/struct-plugin';
import {
  KinemageCategory,
  KinemageCommandListing,
  KinemageId,
  KinemageSessionKinds,
  KinFormatInfo,
} from './struct/types.js';

export {
  type FrameSequence,
  type GoToViewArgs,
  type KinemageArg,
  KinemageCommandIds,
  type KinemageFramesInfo,
  type KinemageGroupInfo,
  KinemageId,
  type KinemageInfo,
  type KinemageMasterInfo,
  type KinemageModel,
  KinemageSessionKinds,
  type KinemageSubgroupInfo,
  KinemageTabId,
  type KinemageViewInfo,
  KinFormatInfo,
  type SetFrameArgs,
  type SetGroupArgs,
  type SetMasterArgs,
  type StepFrameArgs,
} from './struct/types.js';

/** Kinemage, lazy: compose it in `extensions`. */
export const Kinemage: LazyStructExtension = {
  id: KinemageId,
  title: 'Kinemage',
  stub: {
    formats: [KinFormatInfo],
    session: { kinds: KinemageSessionKinds },
    commands: Object.entries(KinemageCommandListing).map(([id, c]) => ({
      id,
      category: KinemageCategory,
      ...c,
      alias: [...c.alias],
    })),
  },
  load: () => import('./struct/plugin.js').then((m) => m.KinemageLoaded),
};
