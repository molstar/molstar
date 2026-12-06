/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The WGSL program of the output step (tone mapping), registered where the effect is imported (in a WebGL-only build
// this module is an empty stub, `esbuild/backend-sets.mjs`)

import { tone_mapping_wgsl } from '../../../gl/webgpu/shader/tone-mapping.wgsl.js';
import { registerWgslProgram } from '@molstar/graphics/gl/extend/webgpu';

registerWgslProgram('tone-mapping', { source: tone_mapping_wgsl, variants: ['compute'] });
