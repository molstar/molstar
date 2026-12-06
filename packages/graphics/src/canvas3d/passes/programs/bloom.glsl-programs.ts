/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The GLSL programs of the bloom pass, registered where the pass is imported (in a WebGPU-only build this module
// is an empty stub, `esbuild/backend-sets.mjs`)

import { down_frag as bloomDown_frag } from '../../../gl/webgl/shader/bloom/down.frag.js';
import { luminosity_frag as bloomLuminosity_frag } from '../../../gl/webgl/shader/bloom/luminosity.frag.js';
import { quad_vert } from '../../../gl/webgl/shader/quad.vert.js';
import { up_frag as bloomUp_frag } from '../../../gl/webgl/shader/bloom/up.frag.js';
import { registerGlslProgram } from '@molstar/graphics/gl/extend/webgl';

registerGlslProgram('Bloom Luminosity', quad_vert, bloomLuminosity_frag);
registerGlslProgram('Bloom Down', quad_vert, bloomDown_frag);
registerGlslProgram('Bloom Up', quad_vert, bloomUp_frag);
