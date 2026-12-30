/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { SplatLightPass } from '@molstar/graphics/canvas3d/passes/splat-light';
import { type CanvasPart, passPart } from '../part.js';

/** Gaussian splats that add light; without it, not drawn (the pass in the start; its loader is `lazy.ts`'s). */
export const SplatLightPart: CanvasPart = passPart('splatLight', SplatLightPass);
