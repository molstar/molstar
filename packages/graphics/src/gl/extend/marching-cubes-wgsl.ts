/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The WGSL of the kernels of the compute marching cubes, registered where its compute module (which imports this) is
// bundled: not among the built-in kernels (`gl/webgpu/shader/kernels.ts`), which every WebGPU context bundles

import { registerWgslKernel } from '../webgpu/shader/kernel-registry.js';
import {
  mc_arena_allocate_segments_wgsl,
  mc_arena_allocate_wgsl,
  mc_arena_count_wgsl,
  mc_arena_emit_wgsl,
  mc_arena_free_wgsl,
  mc_arena_push_wgsl,
  mc_arena_reset_segments_wgsl,
  mc_arena_tail_segments_wgsl,
  mc_arena_tail_wgsl,
} from '../webgpu/shader/marching-cubes-arena.wgsl.js';

for (const [name, source] of [
  ['mc-arena-count', mc_arena_count_wgsl],
  ['mc-arena-emit', mc_arena_emit_wgsl],
  ['mc-arena-allocate', mc_arena_allocate_wgsl],
  ['mc-arena-free', mc_arena_free_wgsl],
  ['mc-arena-push', mc_arena_push_wgsl],
  ['mc-arena-tail', mc_arena_tail_wgsl],
  ['mc-arena-allocate-segments', mc_arena_allocate_segments_wgsl],
  ['mc-arena-tail-segments', mc_arena_tail_segments_wgsl],
  ['mc-arena-reset-segments', mc_arena_reset_segments_wgsl],
] as const) {
  registerWgslKernel(name, source);
}
