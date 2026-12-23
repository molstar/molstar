/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { CanvasBackend } from '../backend.js';
import { WebGL } from './webgl.js';
import { WebGPU } from './webgpu.js';

/** Both backends in the start, WebGPU first where it has WebGL2's features (plugin › Canvas › Backends). */
export const AllBackends: readonly CanvasBackend[] = [WebGPU, WebGL];
