/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The WGSL programs of the smaa pass, registered where the pass is imported (in a WebGL-only build this module
// is an empty stub, `esbuild/backend-sets.mjs`)

import { smaa_blend_wgsl } from '../../../gl/webgpu/shader/smaa.wgsl.js';
import { smaa_edges_wgsl } from '../../../gl/webgpu/shader/smaa.wgsl.js';
import { smaa_weights_wgsl } from '../../../gl/webgpu/shader/smaa.wgsl.js';
import { registerWgslProgram } from '@molstar/graphics/gl/extend/webgpu';

registerWgslProgram('smaa-edges', { source: smaa_edges_wgsl, variants: ['compute'] });
registerWgslProgram('smaa-weights', { source: smaa_weights_wgsl, variants: ['compute'] });
registerWgslProgram('smaa-blend', { source: smaa_blend_wgsl, variants: ['compute'] });
