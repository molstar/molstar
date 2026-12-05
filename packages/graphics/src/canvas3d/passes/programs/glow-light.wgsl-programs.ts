/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The WGSL programs of the glow light pass (their sources by the defines: the transparent textures declared where read), registered where the pass is imported (in a WebGL-only build this module
// is an empty stub, `esbuild/backend-sets.mjs`)

import {
  glow_light_down_wgsl,
  glow_light_gather_wgsl,
  glow_light_reduce_wgsl,
} from '../../../gl/webgpu/shader/glow-light.wgsl.js';
import { registerWgslProgram } from '@molstar/graphics/gl/extend/webgpu';

registerWgslProgram('Glow Light Reduce', { source: glow_light_reduce_wgsl, variants: ['compute'] });
registerWgslProgram('Glow Light Down', { source: glow_light_down_wgsl, variants: ['compute'] });
registerWgslProgram('Glow Light Gather', { source: glow_light_gather_wgsl, variants: ['compute'] });
