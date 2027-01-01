/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { BandsType } from '@molstar/seq-core/render/bands';
import { FrameType } from '@molstar/seq-core/render/frames';
import { VariantsType } from '@molstar/seq-core/render/variants';
import { builtInPart } from './part.js';

/** Regions and sites marked: a chromosome's bands, frames across tracks, variants. */
export const RegionsPart = /* @__PURE__ */ builtInPart('regions', [
  { kind: 'layer-type', type: BandsType },
  { kind: 'layer-type', type: FrameType },
  { kind: 'layer-type', type: VariantsType },
]);
