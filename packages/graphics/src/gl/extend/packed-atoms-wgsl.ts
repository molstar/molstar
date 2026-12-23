/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The WGSL of the kernel reading packed atoms, registered where its compute module (which imports this) is bundled: not
// among the built-in kernels (`gl/webgpu/shader/kernels.ts`), which every WebGPU context bundles

import { registerWgslKernel } from '../webgpu/shader/kernel-registry.js';
import { atoms_gather_wgsl } from '../webgpu/shader/packed-atoms.wgsl.js';

registerWgslKernel('atoms-gather', atoms_gather_wgsl);
