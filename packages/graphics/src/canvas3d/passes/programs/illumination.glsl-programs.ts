/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The GLSL programs of the illumination pass, registered where the pass is imported (in a WebGPU-only build this module
// is an empty stub, `esbuild/backend-sets.mjs`)

import { compose_frag as illuminationCompose_frag } from '../../../gl/webgl/shader/illumination/compose.frag.js';
import { compose_frag as multiSampleCompose_frag } from '../../../gl/webgl/shader/compose.frag.js';
import { quad_vert } from '../../../gl/webgl/shader/quad.vert.js';
import { trace_frag } from '../../../gl/webgl/shader/illumination/trace.frag.js';
import { traceRanges_frag } from '../../../gl/webgl/shader/illumination/trace-ranges.frag.js';
import { denoise_frag } from '../../../gl/webgl/shader/illumination/denoise.frag.js';
import { registerGlslProgram } from '@molstar/graphics/gl/extend/webgl';

registerGlslProgram('trace', quad_vert, trace_frag);
registerGlslProgram('trace-ranges', quad_vert, traceRanges_frag);
registerGlslProgram('illumination-denoise', quad_vert, denoise_frag);
registerGlslProgram('illumination-compose', quad_vert, illuminationCompose_frag);
registerGlslProgram('illumination-multi-sample-compose', quad_vert, multiSampleCompose_frag);
