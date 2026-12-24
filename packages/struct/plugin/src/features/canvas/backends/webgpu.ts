/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { AutoWebGPUBackend, WebGPUBackend } from '@molstar/graphics/gl/contexts/webgpu';
import type { CanvasBackend } from '../backend.js';

/** WebGPU in the start (plugin › Canvas › Backends); its loader is `lazy.ts`'s. */
export const WebGPU: CanvasBackend = { id: 'webgpu', named: [WebGPUBackend], auto: [AutoWebGPUBackend] };
