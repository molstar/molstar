/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The GLSL programs of the wboit pass, registered where the pass is imported (in a WebGPU-only build this module
// is an empty stub, `esbuild/backend-sets.mjs`)

import { evaluateWboit_frag } from '../../../gl/webgl/shader/evaluate-wboit.frag.js';
import { quad_vert } from '../../../gl/webgl/shader/quad.vert.js';
import { registerGlslProgram } from '@molstar/graphics/gl/extend/webgl';

registerGlslProgram('evaluate-wboit', quad_vert, evaluateWboit_frag);
