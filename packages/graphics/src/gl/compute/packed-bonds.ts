/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import {
  getParticlePackedBondsLayout,
  type ParticlePackedBonds,
} from '@molstar/model/model/particles/particle-packed-bonds';
import {
  type ComputeContext,
  KernelCode,
  type KernelRequest,
  type StorageBuffer,
  StorageBufferSpec,
} from '../compute.js';
import type { GraphicsContext } from '../context.js';
import { UniformSpec } from '../renderable/schema.js';
import type { DataArray } from '../renderable/util.js';
import { getKeptKernel } from './kept-kernel.js';
import { getDispatchSize } from './prefix-sum.js';

/**
 * The bonds of a target's sites unpacked on the GPU (`ParticlePackedBonds`): uploaded as a pack holds them, a thread a
 * block of sites, two `u32` a bond written, its sites (the lower first). Nothing unpacked is kept on the CPU
 */
export const PackedBondsKernel = KernelCode('packed-bonds', [64]);

export const PackedBondsSchema = {
  uSiteCount: UniformSpec('i'),
  uBondCount: UniformSpec('i'),
  uBlockCount: UniformSpec('i'),
  /** the first words of the counts and of the stream (`getParticlePackedBondsLayout`) */
  uCountsOffset: UniformSpec('i'),
  uStreamOffset: UniformSpec('i'),
  /** the first word written in `dst` */
  uOutOffset: UniformSpec('i'),
  src: StorageBufferSpec('u32', 'read'),
  dst: StorageBufferSpec('u32', 'read-write'),
};

const PackedBondsKernels: readonly KernelRequest[] = [{ code: PackedBondsKernel, schema: PackedBondsSchema }];
const MaxWorkgroups = 65535;

/** The compute context of `graphics` that unpacks bonds (WebGPU), none elsewhere */
export function getPackedBondsCompute(graphics: GraphicsContext | undefined): ComputeContext | undefined {
  const compute = graphics?.compute;
  return compute?.isKernelSupported(PackedBondsKernel, PackedBondsSchema) ? compute : undefined;
}

/** Its kernel compiled in the background, else at the first write; nothing where it is ready */
export async function preparePackedBonds(compute: ComputeContext): Promise<void> {
  if (!compute.hasKernels(PackedBondsKernels)) await compute.prepareKernels(PackedBondsKernels);
}

/** `bonds` unpacked into `out` from `byteOffset`, 8 bytes a bond, in a compute pass of its own */
export function computePackedBonds(
  compute: ComputeContext,
  siteCount: number,
  bonds: ParticlePackedBonds,
  out: StorageBuffer,
  byteOffset: number,
) {
  if (bonds.count === 0) return;
  const { blocks, counts, stream } = getParticlePackedBondsLayout(siteCount);
  const src = compute.createBuffer(bonds.data.byteLength, 'packed bonds');
  src.write(bonds.data);
  const kernel = getKeptKernel(compute, PackedBondsKernel, PackedBondsSchema, '', {
    uSiteCount: siteCount,
    uBondCount: bonds.count,
    uBlockCount: blocks,
    uCountsOffset: counts,
    uStreamOffset: stream,
    uOutOffset: byteOffset / 4,
    src,
    dst: out,
  });
  const { x, y } = getDispatchSize(Math.ceil(blocks / 64), MaxWorkgroups);
  compute.beginComputePass({ label: 'packed bonds' });
  kernel.dispatch(x, y);
  compute.endComputePass();
  // released once the commands using it ran
  src.destroy();
}

/** zeros never read: the elements are written on the GPU alone */
const NoArray = new Int16Array(4);

/** The bonds as the data of cylinders between their sites (`tCylinderSites`), written where they are drawn */
export function createPackedBondsData(
  compute: ComputeContext,
  siteCount: number,
  bonds: ParticlePackedBonds,
): DataArray<Int16Array> {
  const byteLength = bonds.count * 8;
  return {
    array: NoArray,
    count: bonds.count,
    gpu: {
      compute,
      elementBytes: 8,
      write: (buffer, byteOffset) => {
        computePackedBonds(compute, siteCount, bonds, buffer, byteOffset);
      },
      read: async () => {
        if (byteLength === 0) return new Uint8Array(byteLength);
        const out = compute.createBuffer(byteLength, 'packed bonds read');
        try {
          computePackedBonds(compute, siteCount, bonds, out, 0);
          return new Uint8Array(await out.readAsync(), 0, byteLength).slice();
        } finally {
          out.destroy();
        }
      },
      // holds nothing: a buffer a write
      dispose: () => {},
    },
  };
}
