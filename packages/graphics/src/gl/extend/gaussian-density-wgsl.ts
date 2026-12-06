/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The WGSL of the kernels of the GPU Gaussian density, registered where its compute module (which imports this) is
// bundled: not among the built-in kernels (`gl/webgpu/shader/kernels.ts`), which every WebGPU context bundles

import { registerWgslKernel } from '../webgpu/shader/kernel-registry.js';
import {
  gd_accumulate_wgsl,
  gd_brick_write_wgsl,
  gd_group_wgsl,
  gd_mark_wgsl,
  gd_write_wgsl,
} from '../webgpu/shader/gaussian-density.wgsl.js';

for (const [name, source] of [
  ['gd-accumulate', gd_accumulate_wgsl],
  ['gd-group', gd_group_wgsl],
  ['gd-write', gd_write_wgsl],
  ['gd-mark', gd_mark_wgsl],
  ['gd-brick-write', gd_brick_write_wgsl],
] as const) {
  registerWgslKernel(name, source);
}
