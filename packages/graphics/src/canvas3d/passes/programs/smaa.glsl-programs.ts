/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The GLSL programs of the smaa pass, registered where the pass is imported (in a WebGPU-only build this module
// is an empty stub, `esbuild/backend-sets.mjs`)

import { blend_frag as smaaBlend_frag } from '../../../gl/webgl/shader/smaa/blend.frag.js';
import { blend_vert as smaaBlend_vert } from '../../../gl/webgl/shader/smaa/blend.vert.js';
import { edges_frag as smaaEdges_frag } from '../../../gl/webgl/shader/smaa/edges.frag.js';
import { edges_vert as smaaEdges_vert } from '../../../gl/webgl/shader/smaa/edges.vert.js';
import { weights_frag as smaaWeights_frag } from '../../../gl/webgl/shader/smaa/weights.frag.js';
import { weights_vert as smaaWeights_vert } from '../../../gl/webgl/shader/smaa/weights.vert.js';
import { registerGlslProgram } from '@molstar/graphics/gl/extend/webgl';

registerGlslProgram('smaa-edges', smaaEdges_vert, smaaEdges_frag);
registerGlslProgram('smaa-weights', smaaWeights_vert, smaaWeights_frag);
registerGlslProgram('smaa-blend', smaaBlend_vert, smaaBlend_frag);
