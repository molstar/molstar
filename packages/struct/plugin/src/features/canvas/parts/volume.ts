/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { VolumePass } from '@molstar/graphics/canvas3d/passes/volume';
import { type CanvasPart, passPart } from '../part.js';

/** Direct volumes at a lower resolution; without it, at the full one. */
export const VolumePart: CanvasPart = passPart('volume', VolumePass);
