/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { VolumeTransform } from '@molstar/engine/state/transforms/volume/ops';
import { Grid, type Volume } from '@molstar/model/model/volume';
import type { PlacedKind } from '../../engine/decorators.js';

/** A volume as its transforms place it (plugin › Tools › Move, Placement). */
export const PlacedVolume: PlacedKind = {
  transformer: VolumeTransform,
  centroidOf: (v: Volume) => Grid.getBoundingSphere(v.grid).center,
};
