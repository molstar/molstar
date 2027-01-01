/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import {
  getGridAreaScale,
  GridAreaBins,
  GridAreaBinScale,
  GridAreaDepths,
  GridAreaLines,
  type GridAreaRange,
  type GridLevel,
} from '@molstar/core/math/geometry/grid-levels';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { ValueCell } from '@molstar/core/util/value-cell';
import {
  type ComputeContext,
  KernelCode,
  type KernelRequest,
  type StorageBuffer,
  StorageBufferSpec,
} from '../compute.js';
import type { GraphicsContext } from '../context.js';
import { UniformSpec } from '../renderable/schema.js';
import '../extend/grid-levels.wgsl-programs.js';

// The coarser levels of a grid of values (`core/math/geometry/grid-levels`) made on the GPU, a storage buffer each, and
// their counts by value (`countGridArea`'s) by which each level's iso value is found. In one submission, the counts read
// back once: they hold for every iso value of a side.

const CoarserKernel = KernelCode('grid-levels-coarser', [4, 4, 4]);
const AreaKernel = KernelCode('grid-levels-area', [64]);

const GridSchema = {
  uDim: UniformSpec('v3'),
  uStrides: UniformSpec('v3'),
  uPeriodic: UniformSpec('b'),
  inValues: StorageBufferSpec('f32', 'read'),
};

const CoarserSchema = {
  ...GridSchema,
  uCoarserDim: UniformSpec('v3'),
  outValues: StorageBufferSpec('f32', 'read-write'),
};

const AreaSchema = {
  ...GridSchema,
  uMean: UniformSpec('f'),
  uScale: UniformSpec('f'),
  uBinScale: UniformSpec('f'),
  uFirst: UniformSpec('i'),
  counts: StorageBufferSpec('atomic<u32>', 'read-write'),
};

export const GridLevelsKernels: readonly KernelRequest[] = [
  { code: CoarserKernel, schema: CoarserSchema },
  { code: AreaKernel, schema: AreaSchema },
];

export function isGridLevelsComputeSupported(
  graphics: GraphicsContext,
): graphics is GraphicsContext & { compute: ComputeContext } {
  const { compute } = graphics;
  return !!compute && GridLevelsKernels.every((k) => compute.isKernelSupported(k.code, k.schema));
}

/** A grid's values in a storage buffer (f32), a point at the dot of its place and `strides` */
export interface GridBuffer {
  readonly buffer: StorageBuffer;
  readonly dim: Vec3;
  readonly strides: Vec3;
}

export interface ComputedGridLevels {
  /** the finest first (the buffer given: not destroyed with them) */
  readonly grids: readonly GridBuffer[];
  /** each level's counts by value (`countGridArea`) */
  readonly counts: readonly Uint32Array[];
  readonly byteCount: number;
  destroy: () => void;
}

/** The levels `levels` (`getGridLevels`) of the grid `finest`, the first its own, counted by `range` */
export async function computeGridLevels(
  compute: ComputeContext,
  finest: GridBuffer,
  levels: readonly GridLevel[],
  periodic: boolean,
  range: GridAreaRange,
): Promise<ComputedGridLevels> {
  await compute.prepareKernels(GridLevelsKernels);
  const grids: GridBuffer[] = [finest];
  let byteCount = 0;
  for (const { dim } of levels.slice(1)) {
    const byteLength = dim[0] * dim[1] * dim[2] * 4;
    byteCount += byteLength;
    grids.push({
      buffer: compute.createBuffer(byteLength, 'grid level'),
      dim: Vec3.create(dim[0], dim[1], dim[2]),
      strides: Vec3.create(1, dim[0], dim[0] * dim[1]),
    });
  }
  const countsPerLevel = GridAreaDepths * GridAreaBins;
  const countsBuffer = compute.createBuffer(grids.length * countsPerLevel * 4, 'grid levels counts');
  countsBuffer.clear();

  const values = {
    uDim: ValueCell.create(finest.dim),
    uStrides: ValueCell.create(finest.strides),
    uPeriodic: ValueCell.create(periodic),
    inValues: ValueCell.create(finest.buffer),
  };
  const coarser = {
    ...values,
    uCoarserDim: ValueCell.create(Vec3()),
    outValues: ValueCell.create(countsBuffer),
  };
  const area = {
    ...values,
    uMean: ValueCell.create(range.mean),
    uScale: ValueCell.create(getGridAreaScale(range)),
    uBinScale: ValueCell.create(GridAreaBinScale),
    uFirst: ValueCell.create(0),
    counts: ValueCell.create(countsBuffer),
  };
  const areaKernel = compute.createKernel(AreaKernel, AreaSchema, area);
  let coarserKernel: ReturnType<ComputeContext['createKernel']> | undefined;
  try {
    compute.beginComputePass({ label: 'grid levels' });
    for (let i = 0; i < grids.length; ++i) {
      const grid = grids[i];
      ValueCell.update(values.uDim, grid.dim);
      ValueCell.update(values.uStrides, grid.strides);
      ValueCell.updateIfChanged(values.inValues, grid.buffer);
      ValueCell.updateIfChanged(area.uFirst, i * countsPerLevel);
      areaKernel.dispatch(Math.ceil((3 * GridAreaLines ** 2) / AreaKernel.workgroupSize[0]));
      if (i === grids.length - 1) break;
      const next = grids[i + 1];
      ValueCell.update(coarser.uCoarserDim, next.dim);
      ValueCell.updateIfChanged(coarser.outValues, next.buffer);
      coarserKernel ??= compute.createKernel(CoarserKernel, CoarserSchema, coarser);
      const [x, y, z] = next.dim;
      coarserKernel.dispatch(Math.ceil(x / 4), Math.ceil(y / 4), Math.ceil(z / 4));
    }
    compute.endComputePass();
    const read = new Uint32Array(await countsBuffer.readAsync());
    const counts = grids.map((_, i) => read.subarray(i * countsPerLevel, (i + 1) * countsPerLevel));
    return { grids, counts, byteCount, destroy };
  } catch (e) {
    destroy();
    throw e;
  } finally {
    areaKernel.destroy();
    coarserKernel?.destroy();
    countsBuffer.destroy();
  }

  function destroy() {
    for (const { buffer } of grids.slice(1)) buffer.destroy();
  }
}
