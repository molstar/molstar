/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The WGSL of the kernels of a grid's levels, registered where their compute module (which imports this) is bundled:
// not among the built-in kernels (`gl/webgpu/shader/kernels.ts`), which every WebGPU context bundles

import { registerWgslKernel } from '../webgpu/shader/kernel-registry.js';
import { grid_levels_area_wgsl, grid_levels_coarser_wgsl } from '../webgpu/shader/grid-levels.wgsl.js';

registerWgslKernel('grid-levels-coarser', grid_levels_coarser_wgsl);
registerWgslKernel('grid-levels-area', grid_levels_area_wgsl);
