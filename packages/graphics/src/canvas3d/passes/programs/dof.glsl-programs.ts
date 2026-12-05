/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The GLSL programs of the dof pass, registered where the pass is imported (in a WebGPU-only build this module
// is an empty stub, `esbuild/backend-sets.mjs`)

import { dof_frag } from '../../../gl/webgl/shader/dof.frag.js';
import { quad_vert } from '../../../gl/webgl/shader/quad.vert.js';
import { registerGlslProgram } from '@molstar/graphics/gl/extend/webgl';

registerGlslProgram('dof', quad_vert, dof_frag);
