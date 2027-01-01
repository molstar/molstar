/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The WGSL program of the direct volumes' levels, registered where they are imported (in a WebGL-only build this module
// is an empty stub, `esbuild/backend-sets.mjs`)

import { volume_levels_wgsl } from '../webgpu/shader/volume-levels.wgsl.js';
import { registerWgslProgram } from './webgpu.js';

registerWgslProgram('volume-levels', { source: volume_levels_wgsl, variants: ['compute'] });
