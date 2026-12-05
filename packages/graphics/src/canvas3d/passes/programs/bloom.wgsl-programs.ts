/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The WGSL programs of the bloom pass, registered where the pass is imported (in a WebGL-only build this module
// is an empty stub, `esbuild/backend-sets.mjs`)

import { bloom_down_wgsl, bloom_luminosity_wgsl, bloom_up_wgsl } from '../../../gl/webgpu/shader/bloom.wgsl.js';
import { registerWgslProgram } from '@molstar/graphics/gl/extend/webgpu';

registerWgslProgram('Bloom Luminosity', { source: bloom_luminosity_wgsl, variants: ['compute'] });
registerWgslProgram('Bloom Down', { source: bloom_down_wgsl, variants: ['compute'] });
registerWgslProgram('Bloom Up', { source: bloom_up_wgsl, variants: ['compute'] });
