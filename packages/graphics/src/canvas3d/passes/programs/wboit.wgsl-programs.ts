/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The WGSL programs of the wboit pass, registered where the pass is imported (in a WebGL-only build this module
// is an empty stub, `esbuild/backend-sets.mjs`)

import { evaluate_wboit_wgsl } from '../../../gl/webgpu/shader/wboit.wgsl.js';
import { registerWgslProgram } from '@molstar/graphics/gl/extend/webgpu';

registerWgslProgram('evaluate-wboit', { source: evaluate_wboit_wgsl, variants: ['compute'] });
