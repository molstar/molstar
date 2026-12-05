/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The GLSL programs of the ssao pass, registered where the pass is imported (in a WebGPU-only build this module
// is an empty stub, `esbuild/backend-sets.mjs`)

import { quad_vert } from '../../../gl/webgl/shader/quad.vert.js';
import { ssaoBlur_frag } from '../../../gl/webgl/shader/ssao-blur.frag.js';
import { ssao_frag } from '../../../gl/webgl/shader/ssao.frag.js';
import { registerGlslProgram } from '@molstar/graphics/gl/extend/webgl';

registerGlslProgram('ssao', quad_vert, ssao_frag);
registerGlslProgram('ssao_blur', quad_vert, ssaoBlur_frag);
