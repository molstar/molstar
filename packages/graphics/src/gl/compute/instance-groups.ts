/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { ValueCell } from '@molstar/core/util/value-cell';
import { type ComputeContext, type ComputeKernel, KernelCode, StorageBufferSpec } from '../compute.js';
import type { KernelRequest, KernelValues, StorageBuffer } from '../compute.js';
import { UniformSpec } from '../renderable/schema.js';
import { InstanceCopyKernel, SphereTestSchema } from './cell-cull.js';

/**
 * The instances of a merged object tested by groups, those a workgroup of `instance-copy` takes (consecutive ones),
 * before each is: `instance-groups` tests each group's sphere as a cell's (a thread a group) and lists those left, which
 * alone `instance-copy` is dispatched over (indirect, `instance-group-args`). Why: an instance in a cell not drawn costs
 * a read of its cell all the same, in both phases and for each of a list's layers (a yeast cell's 31.5 M instances
 * 1.3 ms a phase and layer, where the layer drew none). The spheres are made as the cells are (`scene-cells.ts`)
 */
export const InstanceGroupsKernel = KernelCode('instance-groups', [64]);
export const InstanceGroupArgsKernel = KernelCode('instance-group-args', [1]);

/** the instances of a group */
export const GroupInstances = InstanceCopyKernel.workgroupSize[0];

/**
 * The words of `groupWork`: the groups listed so far, those of the list the copy is dispatched over, from `List` on
 * the list (a word a group), after it a word a group whether the first phase's copy went over it
 */
export const GroupWork = { Cursor: 0, Count: 1, List: 2 } as const;
/** in a word of the list: none of the group's instances was looked at in the first phase (what it drew not written) */
export const GroupUnseen = 0x80000000;

export const InstanceGroupsSchema = {
  ...SphereTestSchema,
  uGroupCount: UniformSpec('i'),
  /** 1 in the second phase */
  uPhase: UniformSpec('i'),
  /** per group its sphere */
  groupSpheres: StorageBufferSpec('vec4<f32>', 'read'),
  groupWork: StorageBufferSpec('atomic<u32>', 'read-write'),
};

export const InstanceGroupArgsSchema = {
  /** the workgroups of a row, past them a further one */
  uGroupRow: UniformSpec('i'),
  groupWork: StorageBufferSpec('u32', 'read-write'),
  /** the copy's workgroups */
  groupArgs: StorageBufferSpec('u32', 'read-write'),
};

export const InstanceGroupKernels: readonly KernelRequest[] = [
  { code: InstanceGroupsKernel, schema: InstanceGroupsSchema },
  { code: InstanceGroupArgsKernel, schema: InstanceGroupArgsSchema },
];

/** The groups of a merged object's instances (`InstanceGroupsKernel`) */
export interface InstanceGroups {
  /** what `instance-copy` reads (`InstanceCopySchema`) */
  readonly values: { readonly uGroupCount: ValueCell<number>; readonly groupWork: ValueCell<StorageBuffer> };
  /** per group its sphere, written by the cells' build (`SceneCellTargets.groupSpheres`) */
  readonly spheres: ValueCell<StorageBuffer>;
  /** the groups, 0 for none (the instances copied without) */
  readonly count: number;
  /** the groups of `instances`, none for 0: their spheres to be written then */
  layout: (instances: number) => void;
  /** `copy` over the groups left, in an open compute pass; its kernels prepared (`InstanceGroupKernels`) */
  dispatch: (copy: ComputeKernel, maxRow: number, dispatchItems: (kernel: ComputeKernel, n: number) => void) => void;
  /** the groups the last phase's copy went over: for tests */
  readListed: () => Promise<number>;
  destroy: () => void;
}

export function createInstanceGroups(
  compute: ComputeContext,
  /** what a sphere is tested against, and the phase: the culling's values */
  test: KernelValues<typeof SphereTestSchema & { uPhase: (typeof InstanceGroupsSchema)['uPhase'] }>,
): InstanceGroups {
  const buffer = (label: string, bytes = 16) => ValueCell.create(compute.createBuffer(bytes, label));
  const groupSpheres = buffer('culled group spheres');
  const groupWork = buffer('culled groups');
  const groupArgs = buffer('culled group arguments');
  const uGroupCount = ValueCell.create(0);
  const uGroupRow = ValueCell.create(0);
  let kernels: { readonly groups: ComputeKernel; readonly args: ComputeKernel } | undefined;
  let count = 0;

  const fit = (cell: ValueCell<StorageBuffer>, bytes: number) => {
    if (cell.ref.value.byteLength >= bytes && cell.ref.value.byteLength <= bytes * 2) return;
    const { label } = cell.ref.value;
    cell.ref.value.destroy();
    ValueCell.update(cell, compute.createBuffer(bytes, label));
  };

  return {
    values: { uGroupCount, groupWork },
    spheres: groupSpheres,
    get count() {
      return count;
    },
    layout: (instances) => {
      count = Math.ceil(instances / GroupInstances);
      ValueCell.updateIfChanged(uGroupCount, count);
      fit(groupSpheres, Math.max(16, count * 16));
      fit(groupWork, Math.max(16, (GroupWork.List + count * 2) * 4));
    },
    dispatch: (copy, maxRow, dispatchItems) => {
      kernels ??= {
        groups: compute.createKernel(InstanceGroupsKernel, InstanceGroupsSchema, {
          ...test,
          uGroupCount,
          groupSpheres,
          groupWork,
        }),
        args: compute.createKernel(InstanceGroupArgsKernel, InstanceGroupArgsSchema, {
          uGroupRow,
          groupWork,
          groupArgs,
        }),
      };
      ValueCell.updateIfChanged(uGroupRow, maxRow);
      dispatchItems(kernels.groups, count);
      kernels.args.dispatch(1);
      copy.dispatchIndirect(groupArgs.ref.value, 0);
    },
    async readListed() {
      compute.submit();
      return new Uint32Array(await groupWork.ref.value.readAsync(GroupWork.Count * 4, 4))[0];
    },
    destroy: () => {
      kernels?.groups.destroy();
      kernels?.args.destroy();
      for (const cell of [groupSpheres, groupWork, groupArgs]) cell.ref.value.destroy();
    },
  };
}
