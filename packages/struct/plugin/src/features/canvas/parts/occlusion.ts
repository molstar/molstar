/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { OcclusionProducer } from '@molstar/graphics/canvas3d/effects/occlusion';
import { type CanvasPart, effectPart } from '../part.js';

/** The effect in the start (plugin › Canvas › Parts); its loader is `lazy.ts`'s. */
export const OcclusionPart: CanvasPart = effectPart(OcclusionProducer);
