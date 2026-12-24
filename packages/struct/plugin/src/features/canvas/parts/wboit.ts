/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { WboitPass } from '@molstar/graphics/canvas3d/passes/wboit';
import { type CanvasPart, passPart } from '../part.js';

/** Weighted blended transparency; without it, blended. */
export const WboitPart: CanvasPart = passPart('wboit', WboitPass);
