/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { ValueCell } from '@molstar/core/util';
import type { ComputeContext, ComputeKernel, KernelCode, KernelKindValue, KernelSchema } from '../compute.js';

/** The values of a kept kernel's schema (`getKeptKernel`), not in cells */
export type KeptKernelValues<S extends KernelSchema> = { [K in keyof S]: KernelKindValue[S[K]['kind']] };

interface KeptKernel {
  readonly kernel: ComputeKernel;
  readonly cells: { [k: string]: ValueCell<unknown> };
}

const KeptKernels = new WeakMap<ComputeContext, Map<string, KeptKernel>>();

/**
 * The kernel of `code` kept by `compute` for `variant` (its define values: one kernel each, never updated), its values
 * set to `values` (created with them the first time). For kernels dispatched once a call by many calls (a smoothing's
 * splat and sampling, a surface each: thousands of a merged object's build): a kernel made each call builds its keys,
 * its uniform writer and its bind groups anew. Its uniforms are written where changed (a ring slot each dispatch that
 * changed them), its bind groups kept by its resources (`createKernel`). Dropped with the context
 */
export function getKeptKernel<S extends KernelSchema>(
  compute: ComputeContext,
  code: KernelCode,
  schema: S,
  variant: string,
  values: KeptKernelValues<S>,
): ComputeKernel {
  let kernels = KeptKernels.get(compute);
  if (!kernels) KeptKernels.set(compute, (kernels = new Map()));
  const key = `${code.id}:${variant}`;
  const kept = kernels.get(key);
  if (kept) {
    for (const k in values) ValueCell.update(kept.cells[k], values[k]);
    return kept.kernel;
  }
  const cells: { [k: string]: ValueCell<unknown> } = {};
  for (const k in values) cells[k] = ValueCell.create(values[k]);
  const kernel = compute.createKernel(code, schema, cells as never);
  kernels.set(key, { kernel, cells });
  return kernel;
}
