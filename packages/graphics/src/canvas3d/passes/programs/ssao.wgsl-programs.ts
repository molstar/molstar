/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The WGSL programs of the ssao pass, registered where the pass is imported (in a WebGL-only build this module
// is an empty stub, `esbuild/backend-sets.mjs`)

import { ssao_blur_wgsl } from '../../../gl/webgpu/shader/ssao-blur.wgsl.js';
import { ssao_wgsl } from '../../../gl/webgpu/shader/ssao.wgsl.js';
import { registerWgslProgram } from '@molstar/graphics/gl/extend/webgpu';

registerWgslProgram('ssao', { source: ssao_wgsl, variants: ['compute'] });
registerWgslProgram('ssao_blur', { source: ssao_blur_wgsl, variants: ['compute'] });
