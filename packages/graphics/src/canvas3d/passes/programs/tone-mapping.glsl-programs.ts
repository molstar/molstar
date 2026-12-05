/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The GLSL program of the output step (tone mapping), registered where the effect is imported (in a WebGPU-only build
// this module is an empty stub, `esbuild/backend-sets.mjs`)

import { tone_mapping_frag } from '../../../gl/webgl/shader/tone-mapping.frag.js';
import { quad_vert } from '../../../gl/webgl/shader/quad.vert.js';
import { registerGlslProgram } from '@molstar/graphics/gl/extend/webgl';

registerGlslProgram('tone-mapping', quad_vert, tone_mapping_frag);
