/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { MinimalStructPluginSpec } from '@molstar/struct-plugin';
import { Focus, Hover, Selection, Sequence, Superposition } from '@molstar/struct-plugin/default';
import { RowsPart } from '@molstar/struct-plugin/features/sequence/parts/rows';

/** What this page uses of Mol*: what is not named here is not in its file. */
// #region features
export const features = [
  ...MinimalStructPluginSpec().features!,
  Selection,
  Focus,
  Hover,
  Superposition,
  // an alignment is drawn as rows
  Sequence.with({ parts: [RowsPart] }),
];
// #endregion
