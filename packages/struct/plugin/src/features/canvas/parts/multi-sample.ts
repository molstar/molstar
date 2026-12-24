/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { MultiSamplePass } from '@molstar/graphics/canvas3d/passes/multi-sample';
import { type CanvasPart, passPart } from '../part.js';

/** Multi-sampling, the canvas's and every image's. */
export const MultiSamplePart: CanvasPart = passPart('multiSample', MultiSamplePass);
