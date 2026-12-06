/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The GLSL programs of the clip-ghost pass, registered where the pass is imported (in a WebGPU-only build this module
// is an empty stub, `esbuild/backend-sets.mjs`)

import { clipGhost_frag } from '../../../gl/webgl/shader/clip-ghost.frag.js';
import { quad_vert } from '../../../gl/webgl/shader/quad.vert.js';
import { registerGlslProgram } from '@molstar/graphics/gl/extend/webgl';

registerGlslProgram('clip-ghost', quad_vert, clipGhost_frag);
