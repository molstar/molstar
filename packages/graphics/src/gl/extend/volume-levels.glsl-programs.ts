/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The GLSL program of the direct volumes' levels, registered where they are imported (in a WebGPU-only build this module
// is an empty stub, `esbuild/backend-sets.mjs`)

import { quad_vert } from '../webgl/shader/quad.vert.js';
import { volumeLevels_frag } from '../webgl/shader/volume-levels.frag.js';
import { registerGlslProgram } from './webgl.js';

registerGlslProgram('volume-levels', quad_vert, volumeLevels_frag);
