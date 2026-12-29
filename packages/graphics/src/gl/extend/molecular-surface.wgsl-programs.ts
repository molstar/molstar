/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The WGSL of the kernels of the GPU molecular surface, registered where its compute module (which imports this) is
// bundled: not among the built-in kernels (`gl/webgpu/shader/kernels.ts`), which every WebGPU context bundles

import { registerWgslKernel } from '../webgpu/shader/kernel-registry.js';
import {
  ses_arcs_wgsl,
  ses_atoms_wgsl,
  ses_bin_wgsl,
  ses_brick_args_wgsl,
  ses_brick_bases_wgsl,
  ses_brick_kept_wgsl,
  ses_brick_segment_slots_wgsl,
  ses_brick_segments_wgsl,
  ses_brick_slots_wgsl,
  ses_brick_write_wgsl,
  ses_candidate_args_wgsl,
  ses_circles_wgsl,
  ses_mark_arcs_wgsl,
  ses_mark_atoms_wgsl,
  ses_mark_points_wgsl,
  ses_neighbour_count_wgsl,
  ses_neighbour_fill_wgsl,
  ses_points_wgsl,
  ses_scatter_wgsl,
  ses_write_wgsl,
} from '../webgpu/shader/molecular-surface.wgsl.js';

for (const [name, source] of [
  ['ses-bin', ses_bin_wgsl],
  ['ses-scatter', ses_scatter_wgsl],
  ['ses-neighbour-count', ses_neighbour_count_wgsl],
  ['ses-neighbour-fill', ses_neighbour_fill_wgsl],
  ['ses-atoms', ses_atoms_wgsl],
  ['ses-circles', ses_circles_wgsl],
  ['ses-arcs', ses_arcs_wgsl],
  ['ses-points', ses_points_wgsl],
  ['ses-write', ses_write_wgsl],
  ['ses-mark-atoms', ses_mark_atoms_wgsl],
  ['ses-mark-arcs', ses_mark_arcs_wgsl],
  ['ses-mark-points', ses_mark_points_wgsl],
  ['ses-brick-slots', ses_brick_slots_wgsl],
  ['ses-brick-write', ses_brick_write_wgsl],
  ['ses-brick-args', ses_brick_args_wgsl],
  ['ses-brick-kept', ses_brick_kept_wgsl],
  ['ses-brick-bases', ses_brick_bases_wgsl],
  ['ses-brick-segment-slots', ses_brick_segment_slots_wgsl],
  ['ses-brick-segments', ses_brick_segments_wgsl],
  ['ses-candidate-args', ses_candidate_args_wgsl],
] as const) {
  registerWgslKernel(name, source);
}
