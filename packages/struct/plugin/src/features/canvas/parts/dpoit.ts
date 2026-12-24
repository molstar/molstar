/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { DpoitPass } from '@molstar/graphics/canvas3d/passes/dpoit';
import { type CanvasPart, passPart } from '../part.js';

/** Depth-peeled transparency; without it, blended. */
export const DpoitPart: CanvasPart = passPart('dpoit', DpoitPass);
