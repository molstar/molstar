/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { ValueCell } from '@molstar/core/util';
import type { ComputeContext, ComputeKernel, KernelCode, KernelSchema, KernelValues } from '../compute.js';

type Kept = {
  readonly code: KernelCode;
  readonly kernel: ComputeKernel;
  readonly values: { [k: string]: ValueCell<any> };
  /** how many values it has */
  readonly count: number;
};

/**
 * Kernels kept between computations that create the same ones each time (a field per unit and frame, an isosurface per
 * extraction), by call site: each with its own value cells, which take the values of a computation. Bound to the same
 * resources, a kernel then reuses its bind groups and uniform slot, where creating them again per computation was most
 * of a small computation's CPU time (a structure of many units, a trajectory's frames)
 */
export class KeptKernels {
  private compute: ComputeContext | undefined = undefined;
  private readonly kept = new Map<string, Kept>();

  /** The kernel of `code` at the call site `id` (a kernel dispatched twice in one computation: an id each) */
  get(
    compute: ComputeContext,
    id: string,
    code: KernelCode,
    schema: KernelSchema,
    values: { [k: string]: ValueCell<any> },
  ): ComputeKernel {
    // of another context (a restore, a backend switch): its kernels are gone
    if (this.compute !== compute) {
      this.destroy();
      this.compute = compute;
    }
    let kept = this.kept.get(id);
    // of other values (another schema at the call site: a surface's input a buffer, then a texture): made again
    if (kept && kept.code === code) {
      let count = 0;
      let same = true;
      for (const k in values) {
        same &&= k in kept.values;
        count++;
      }
      if (!same || count !== kept.count) kept = undefined;
    }
    if (!kept || kept.code !== code) {
      this.kept.get(id)?.kernel.destroy();
      const own: { [k: string]: ValueCell<any> } = {};
      for (const k in values) own[k] = ValueCell.create(values[k].ref.value);
      const kernel = compute.createKernel(code, schema, own as KernelValues<KernelSchema>);
      kept = { code, kernel, values: own, count: Object.keys(own).length };
      this.kept.set(id, kept);
      return kept.kernel;
    }
    let definesChanged = false;
    for (const k in values) {
      const value = values[k].ref.value;
      const cell = kept.values[k];
      if (cell.ref.value === value) continue;
      ValueCell.update(cell, value);
      if (schema[k].type === 'define') definesChanged = true;
    }
    if (definesChanged) kept.kernel.update();
    return kept.kernel;
  }

  destroy() {
    for (const { kernel } of this.kept.values()) kernel.destroy();
    this.kept.clear();
    this.compute = undefined;
  }
}
