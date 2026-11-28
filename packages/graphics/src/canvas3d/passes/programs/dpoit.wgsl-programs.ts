/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The WGSL programs of the dpoit pass, registered where the pass is imported (in a WebGL-only build this module
// is an empty stub, `esbuild/backend-sets.mjs`)

import { blend_back_dpoit_wgsl } from '../../../gl/webgpu/shader/dpoit.wgsl.js';
import { evaluate_dpoit_wgsl } from '../../../gl/webgpu/shader/dpoit.wgsl.js';
import { registerWgslProgram } from '@molstar/graphics/gl/extend/webgpu';

registerWgslProgram('blend-back-dpoit', { source: blend_back_dpoit_wgsl, variants: ['compute'] });
registerWgslProgram('evaluate-dpoit', { source: evaluate_dpoit_wgsl, variants: ['compute'] });
