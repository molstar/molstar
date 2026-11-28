/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The WGSL programs of the volume pass, registered where the pass is imported (in a WebGL-only build this module
// is an empty stub, `esbuild/backend-sets.mjs`)

import { volume_composite_wgsl } from '../../../gl/webgpu/shader/volume-composite.wgsl.js';
import { registerWgslProgram } from '@molstar/graphics/gl/extend/webgpu';

registerWgslProgram('volume-composite', { source: volume_composite_wgsl, variants: ['compute'] });
