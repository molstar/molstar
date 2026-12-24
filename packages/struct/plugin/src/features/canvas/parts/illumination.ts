/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { IlluminationPass } from '@molstar/graphics/canvas3d/passes/illumination';
import { type CanvasPart, passPart } from '../part.js';

/** The pass in the start (plugin › Canvas › Parts); its loader is `lazy.ts`'s. */
export const IlluminationPart: CanvasPart = passPart('illumination', IlluminationPass);
