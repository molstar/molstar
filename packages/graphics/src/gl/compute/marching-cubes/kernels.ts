/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */
import { type ComputeContext, KernelCode } from '../../compute.js';
import type { GraphicsContext } from '../../context.js';

/**
 * The compute marching cubes' kernels and whether they run, without their WGSL: `compute.ts` registers it, so that what
 * only asks (`isComputeIsosurfaceSupported`: a representation choosing its visuals) bundles none of it; where
 * `compute.ts` is not bundled the kernels are not supported, and the surfaces take their other paths
 */

export const WorkgroupSize: [number, number, number] = [4, 4, 4];

export const McArenaCountKernel = KernelCode('mc-arena-count', WorkgroupSize);
export const McArenaEmitKernel = KernelCode('mc-arena-emit', WorkgroupSize);
export const McArenaAllocateKernel = KernelCode('mc-arena-allocate', [1]);
export const McArenaFreeKernel = KernelCode('mc-arena-free', [1]);
export const McArenaPushKernel = KernelCode('mc-arena-push', [1]);
export const McArenaTailKernel = KernelCode('mc-arena-tail', [64]);
/** Of a batch's units extracted together (`extractArenaIsosurfaces`) */
export const McArenaAllocateSegmentsKernel = KernelCode('mc-arena-allocate-segments', [1]);
export const McArenaTailSegmentsKernel = KernelCode('mc-arena-tail-segments', [64]);
export const McArenaResetSegmentsKernel = KernelCode('mc-arena-reset-segments', [64]);

export function isComputeIsosurfaceSupported(
  graphics: GraphicsContext,
): graphics is GraphicsContext & { compute: ComputeContext } {
  const { compute } = graphics;
  if (!compute) return false;
  return [
    McArenaCountKernel,
    McArenaAllocateKernel,
    McArenaEmitKernel,
    McArenaFreeKernel,
    McArenaPushKernel,
    McArenaTailKernel,
  ].every((k) => compute.isKernelSupported(k));
}
