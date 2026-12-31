/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { MinimalStructPluginSpec } from '@molstar/struct-plugin';
import { Focus, Hover, Selection, Sequence } from '@molstar/struct-plugin/default';
import { FilesPart } from '@molstar/struct-plugin/features/sequence/parts/files';
import { PairsPart } from '@molstar/struct-plugin/features/sequence/parts/pairs';
import { RingsPart } from '@molstar/struct-plugin/features/sequence/parts/rings';
import { TargetsFormat } from './targets-format.js';

/** What this page uses of Mol*: what is not named here is not in its file. */
// #region features
export const features = [
  ...MinimalStructPluginSpec().features!,
  Selection,
  Focus,
  Hover,
  // letters and tracks are drawn by Sequence itself; the rest is named: rings, the links across them,
  // the files that Seq* reads, and a format of this page's own
  Sequence.with({ parts: [RingsPart, PairsPart, FilesPart, TargetsFormat] }),
];
// #endregion
