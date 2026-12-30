/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ClipGhostPass } from './clip-ghost.js';
import { DpoitPass } from './dpoit.js';
import { IlluminationPass } from './illumination.js';
import { MultiSamplePass } from './multi-sample.js';
import type { PassSet } from './pass-set.js';
import { SplatLightPass } from './splat-light.js';
import { VolumePass } from './volume.js';
import { WboitPass } from './wboit.js';

/**
 * Every optional pass, for a context to draw with (`Canvas3DContext.Attribs.passes`): a context given none draws
 * none
 */
export const DefaultPasses: PassSet = {
  wboit: WboitPass,
  dpoit: DpoitPass,
  volume: VolumePass,
  clipGhost: ClipGhostPass,
  splatLight: SplatLightPass,
  illumination: IlluminationPass,
  multiSample: MultiSamplePass,
};
