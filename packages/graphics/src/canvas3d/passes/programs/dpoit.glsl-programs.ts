/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The GLSL programs of the dpoit pass, registered where the pass is imported (in a WebGPU-only build this module
// is an empty stub, `esbuild/backend-sets.mjs`)

import { blendBackDpoit_frag } from '../../../gl/webgl/shader/blend-back-dpoit.frag.js';
import { evaluateDpoit_frag } from '../../../gl/webgl/shader/evaluate-dpoit.frag.js';
import { quad_vert } from '../../../gl/webgl/shader/quad.vert.js';
import { registerGlslProgram } from '@molstar/graphics/gl/extend/webgl';

registerGlslProgram('blend-back-dpoit', quad_vert, blendBackDpoit_frag);
registerGlslProgram('evaluate-dpoit', quad_vert, evaluateDpoit_frag);
