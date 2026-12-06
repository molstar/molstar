/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The GLSL programs of the glow light pass, registered where the pass is imported (in a WebGPU-only build this module
// is an empty stub, `esbuild/backend-sets.mjs`)

import { down_frag as glowLightDown_frag } from '../../../gl/webgl/shader/glow-light/down.frag.js';
import { gather_frag as glowLightGather_frag } from '../../../gl/webgl/shader/glow-light/gather.frag.js';
import { reduce_frag as glowLightReduce_frag } from '../../../gl/webgl/shader/glow-light/reduce.frag.js';
import { quad_vert } from '../../../gl/webgl/shader/quad.vert.js';
import { registerGlslProgram } from '@molstar/graphics/gl/extend/webgl';

registerGlslProgram('Glow Light Reduce', quad_vert, glowLightReduce_frag);
registerGlslProgram('Glow Light Down', quad_vert, glowLightDown_frag);
registerGlslProgram('Glow Light Gather', quad_vert, glowLightGather_frag);
