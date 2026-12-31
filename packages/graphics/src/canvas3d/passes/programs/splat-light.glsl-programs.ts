/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The GLSL program of the splat light pass, registered where the pass is imported (in a WebGPU-only build this module
// is an empty stub, `esbuild/backend-sets.mjs`)

import { quad_vert } from '../../../gl/webgl/shader/quad.vert.js';
import { splatLight_frag } from '../../../gl/webgl/shader/splat-light.frag.js';
import { registerGlslProgram } from '@molstar/graphics/gl/extend/webgl';

registerGlslProgram('splat-light', quad_vert, splatLight_frag);
