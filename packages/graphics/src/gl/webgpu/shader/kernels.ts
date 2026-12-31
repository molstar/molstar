/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import {
  color_accumulate_mesh_wgsl,
  color_accumulate_wgsl,
  color_normalize_buffer_wgsl,
  color_normalize_wgsl,
} from './color-smoothing.wgsl.js';
import { layer_sample_arena_vertices_wgsl, layer_sample_vertices_wgsl } from './layer-sampling.wgsl.js';
import { scan_add_wgsl, scan_block_wgsl } from './prefix-sum.wgsl.js';
import {
  cell_cull_wgsl,
  cull_args_wgsl,
  instance_copy_wgsl,
  instance_group_args_wgsl,
  instance_groups_wgsl,
} from './cell-cull.wgsl.js';
import { scene_cell_bin_wgsl, scene_cell_spheres_wgsl } from './scene-cells.wgsl.js';
import { culled_poses_wgsl } from './culled-poses.wgsl.js';
import {
  paged_cull_args_wgsl,
  paged_cull_relayout_wgsl,
  paged_cull_compose_wgsl,
  paged_cull_select_args_wgsl,
  paged_cull_groups_wgsl,
  paged_cull_select_wgsl,
  paged_cull_wants_wgsl,
  paged_cull_wgsl,
} from './paged-cull.wgsl.js';
import { paged_pick_wgsl } from './paged-pick.wgsl.js';
import { packed_bonds_wgsl } from './packed-bonds.wgsl.js';
import { u32_runs_wgsl } from './u32-runs.wgsl.js';
import {
  sphere_raster_args_wgsl,
  sphere_raster_blocks_args_wgsl,
  sphere_raster_blocks_wgsl,
  sphere_raster_cull_wgsl,
  sphere_raster_regions_wgsl,
  sphere_raster_wgsl,
} from './sphere-raster.wgsl.js';
import { SphereRasterChunksPerWorkgroup, SphereRasterWideChunksPerWorkgroup } from '../../compute/sphere-raster.js';
import { splat_centers_wgsl, splat_keys_wgsl, splat_scatter_wgsl } from './splat-sort.wgsl.js';
import { registerWgslKernel } from './kernel-registry.js';

/**
 * WGSL compute kernels by the name of their `KernelCode`, like `programs.ts` for render programs; the surfaces' (the
 * Gaussian density's, the molecular surface's, the compute marching cubes') are registered by their compute modules,
 * so that only a bundle with those surfaces holds them
 */
const BuiltInKernels: [name: string, source: string][] = [
  ['scan-block', scan_block_wgsl],
  ['scan-add', scan_add_wgsl],
  ['splat-keys', splat_keys_wgsl],
  ['splat-scatter', splat_scatter_wgsl],
  ['splat-centers', splat_centers_wgsl],
  ['color-smoothing-accumulate', color_accumulate_wgsl],
  ['color-smoothing-accumulate-mesh', color_accumulate_mesh_wgsl],
  ['color-smoothing-normalize', color_normalize_wgsl],
  ['color-smoothing-normalize-buffer', color_normalize_buffer_wgsl],
  ['layer-sample-vertices', layer_sample_vertices_wgsl],
  ['layer-sample-arena-vertices', layer_sample_arena_vertices_wgsl],
  ['cell-cull', cell_cull_wgsl],
  ['instance-groups', instance_groups_wgsl],
  ['instance-group-args', instance_group_args_wgsl],
  ['instance-copy', instance_copy_wgsl],
  ['cull-args', cull_args_wgsl],
  ['scene-cell-bin', scene_cell_bin_wgsl],
  ['scene-cell-spheres', scene_cell_spheres_wgsl],
  ['culled-poses', culled_poses_wgsl],
  ['paged-cull-compose', paged_cull_compose_wgsl],
  ['paged-cull-select', paged_cull_select_wgsl],
  ['paged-cull-groups', paged_cull_groups_wgsl],
  ['paged-cull-select-args', paged_cull_select_args_wgsl],
  ['paged-cull-wants', paged_cull_wants_wgsl],
  ['paged-cull', paged_cull_wgsl],
  ['paged-cull-args', paged_cull_args_wgsl],
  ['paged-cull-relayout', paged_cull_relayout_wgsl],
  ['paged-pick', paged_pick_wgsl],
  ['u32-runs', u32_runs_wgsl],
  ['packed-bonds', packed_bonds_wgsl],
  ['sphere-raster-cull', sphere_raster_cull_wgsl],
  ['sphere-raster-regions', sphere_raster_regions_wgsl],
  ['sphere-raster-blocks', sphere_raster_blocks_wgsl],
  ['sphere-raster-blocks-args', sphere_raster_blocks_args_wgsl],
  ['sphere-raster-args', sphere_raster_args_wgsl],
  ['sphere-raster', sphere_raster_wgsl(SphereRasterChunksPerWorkgroup)],
  ['sphere-raster-wide', sphere_raster_wgsl(SphereRasterWideChunksPerWorkgroup)],
];
for (const [name, source] of BuiltInKernels) registerWgslKernel(name, source);

export { getWgslKernel, getWgslKernelNames, registerWgslKernel } from './kernel-registry.js';
