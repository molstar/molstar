/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The WGSL programs of the illumination pass, registered where the pass is imported (in a WebGL-only build this module
// is an empty stub, `esbuild/backend-sets.mjs`)

import { illumination_compose_wgsl } from '../../../gl/webgpu/shader/illumination.wgsl.js';
import { multi_sample_compose_wgsl } from '../../../gl/webgpu/shader/multi-sample.wgsl.js';
import { trace_wgsl } from '../../../gl/webgpu/shader/illumination.wgsl.js';
import { trace_ranges_wgsl } from '../../../gl/webgpu/shader/trace-ranges.wgsl.js';
import { denoise_wgsl } from '../../../gl/webgpu/shader/denoise.wgsl.js';
import { registerWgslProgram } from '@molstar/graphics/gl/extend/webgpu';

registerWgslProgram('trace', { source: trace_wgsl, variants: ['compute'] });
registerWgslProgram('trace-ranges', { source: trace_ranges_wgsl, variants: ['compute'] });
registerWgslProgram('illumination-denoise', { source: denoise_wgsl, variants: ['compute'] });
registerWgslProgram('illumination-compose', { source: illumination_compose_wgsl, variants: ['compute'] });
registerWgslProgram('illumination-multi-sample-compose', { source: multi_sample_compose_wgsl, variants: ['compute'] });
