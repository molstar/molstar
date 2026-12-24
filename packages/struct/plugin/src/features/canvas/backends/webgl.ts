/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { WebGL2Backend, WebGLBackend } from '@molstar/graphics/gl/contexts/webgl';
import type { CanvasBackend } from '../backend.js';

/** WebGL in the start, WebGL2 else WebGL1 (plugin › Canvas › Backends); its loader is `lazy.ts`'s. */
export const WebGL: CanvasBackend = { id: 'webgl', named: [WebGL2Backend, WebGLBackend] };
