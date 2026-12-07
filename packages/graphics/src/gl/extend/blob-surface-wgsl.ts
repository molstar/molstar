/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The WGSL of the kernels of the GPU blob surface, registered where its compute module (which imports this) is
// bundled: not among the built-in kernels (`gl/webgpu/shader/kernels.ts`), which every WebGPU context bundles

import { BlobShDegreeBound, BlobShFitMaxDegree, getBlobShKernelNames } from '../compute/blob-sh-layout.js';
import { registerWgslKernel } from '../webgpu/shader/kernel-registry.js';
import {
  blob_assign_wgsl,
  blob_batch_args_wgsl,
  blob_batch_assign_wgsl,
  blob_batch_count_wgsl,
  blob_batch_key_wgsl,
  blob_batch_scatter_wgsl,
  blob_batch_update_wgsl,
  blob_bin_args_wgsl,
  blob_field_fill_wgsl,
  blob_field_groups_wgsl,
  blob_field_mark_wgsl,
  blob_field_records_wgsl,
  blob_bin_wgsl,
  blob_bins_wgsl,
  blob_centre_bin_wgsl,
  blob_count_wgsl,
  blob_fit_sh_wgsl,
  getBlobFieldFillWgsl,
  getBlobFitShWgsl,
  blob_fit_wgsl,
  blob_occupied_wgsl,
  blob_ranges_wgsl,
  blob_scatter_wgsl,
  blob_seeds_wgsl,
} from '../webgpu/shader/blob-surface.wgsl.js';

for (const [name, source] of [
  ['blob-bin', blob_bin_wgsl],
  ['blob-scatter', blob_scatter_wgsl],
  ['blob-occupied', blob_occupied_wgsl],
  ['blob-bins', blob_bins_wgsl],
  ['blob-bin-args', blob_bin_args_wgsl],
  ['blob-seeds', blob_seeds_wgsl],
  ['blob-centre-bin', blob_centre_bin_wgsl],
  ['blob-assign', blob_assign_wgsl],
  ['blob-count', blob_count_wgsl],
  ['blob-ranges', blob_ranges_wgsl],
  ['blob-fit', blob_fit_wgsl],
  ['blob-fit-sh', blob_fit_sh_wgsl],
  ['blob-batch-key', blob_batch_key_wgsl],
  ['blob-batch-args', blob_batch_args_wgsl],
  ['blob-batch-assign', blob_batch_assign_wgsl],
  ['blob-batch-count', blob_batch_count_wgsl],
  ['blob-batch-scatter', blob_batch_scatter_wgsl],
  ['blob-batch-update', blob_batch_update_wgsl],
  ['blob-field-mark', blob_field_mark_wgsl],
  ['blob-field-groups', blob_field_groups_wgsl],
  ['blob-field-fill', blob_field_fill_wgsl],
  ['blob-field-records', blob_field_records_wgsl],
] as const) {
  registerWgslKernel(name, source);
}

// spherical harmonics past the default kernels' degree: kernels compiled for each degree (used where the device's
// workgroup memory holds its normal equations, `getBlobShMaxDegree`)
for (let degree = BlobShFitMaxDegree + 1; degree <= BlobShDegreeBound; ++degree) {
  const names = getBlobShKernelNames(degree);
  registerWgslKernel(names.fit, getBlobFitShWgsl(degree));
  registerWgslKernel(names.fill, getBlobFieldFillWgsl(degree));
}
