/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A case of the quick allocation tier (`perfTests` in `vitest.mjs`): its bytes a step, read against the package's
// baseline, and a positive control (the same step plus a known leak) that the measurement must see. The control's leak
// is `leak`'s 88 bytes for a step that allocates little and steadily; a step of kilobytes, or one whose windows
// disagree by more than a few bytes, gets a leak scaled to it, or the leak would hide in its noise.

import { expect, inject } from 'vitest';
import { type Alloc, type AllocOptions, measureBytesPerStep } from './alloc.js';
import { leak, leaking } from './heap.js';

export { type Alloc, type AllocOptions, measureBytesPerStep } from './alloc.js';

/** What a case leaves on its test's meta, for the reporter. */
export interface AllocRecord {
  id: string;
  bytesPerStep: number;
  /** Absent for a case new to the baseline, and for a control. */
  baseline?: number;
  /** A control's bytes a step over its case's. */
  control?: number;
  note: string;
}

declare module 'vitest' {
  interface ProvidedContext {
    perfBaseline: Record<string, number>;
    perfUpdate: boolean;
    perfThreshold: number;
  }
  interface TaskMeta {
    alloc?: AllocRecord[];
  }
}

/** Bytes a step a case may grow by over its baseline: the threshold, or a tenth of a larger baseline. */
export const allowance = (baseline: number, threshold: number): number => Math.max(threshold, 0.1 * baseline);

/** The bytes `leak` adds a step. */
export const LEAK_BYTES = 88;
/** A step allocating more than this (bytes) gets a scaled control. */
export const SCALED_ABOVE = 1_024;
/** So does one whose windows spread by more than this (bytes). */
export const SPREAD_ABOVE = 32;
/** The smallest scaled control (bytes a step). */
export const SCALED_MIN = 4_096;
/** A scaled control's share of its step. */
export const SCALED_SHARE = 0.03;

/** The leak a case's control adds a step: 88 bytes, or scaled to the step and its spread. */
export function scaledBytes(r: Pick<Alloc, 'bytesPerStep' | 'spread'>): number {
  if (r.bytesPerStep <= SCALED_ABOVE && r.spread <= SPREAD_ABOVE) return LEAK_BYTES;
  return Math.max(SCALED_MIN, Math.ceil(SCALED_SHARE * r.bytesPerStep), Math.ceil(8 * r.spread));
}

/** A JavaScript array's header and a slot, in bytes. */
const ArrayHeader = 16;
const Slot = 8;
const held: unknown[] = [undefined];

/** `step`, then an array of about `bytes` that replaces the previous one (a leak of that size a step). */
export const leakingBytes =
  (step: (i: number) => void, bytes: number) =>
  (i: number): void => {
    step(i);
    held[0] = new Array(Math.max(0, Math.round((bytes - ArrayHeader) / Slot))).fill(i);
  };

/** A case's options; a case without a control says why. */
export type QuickOptions = AllocOptions & ({ control?: true } | { control: false; why: string });

/** The test's own task (`it(name, ({ task }) => …)`), whose meta carries the records. */
export interface QuickTask {
  meta: { alloc?: AllocRecord[] };
}

// `leak` optimized before any control runs, once a process
for (let k = 0; k < 20_000; k++) leak(k);

/**
 * Measures `step`, records it as `id`, holds it to the baseline (unless updating) and checks that its control is seen:
 * at least three quarters of the control's leak over the case.
 */
export function quickCase(
  task: QuickTask,
  id: string,
  step: (i: number) => void,
  options: QuickOptions = {},
): { r: Alloc; c?: Alloc } {
  const r = measureBytesPerStep(step, options);
  const baseline = inject('perfBaseline')[id];
  task.meta.alloc ??= [];
  const records = task.meta.alloc;
  records.push({ id, bytesPerStep: r.bytesPerStep, baseline, note: r.note });

  let c: Alloc | undefined;
  let controlBytes = 0;
  if (options.control !== false) {
    const steps = options.steps ?? 1_000;
    const warm = Math.max(steps, 40);
    controlBytes = scaledBytes(r);
    const control = controlBytes === LEAK_BYTES ? leaking(step) : leakingBytes(step, controlBytes);
    c = measureBytesPerStep(control, { warmSteps: warm, steps, windows: 3, maxWarmSteps: warm });
    const prefix = controlBytes === LEAK_BYTES ? '' : `${controlBytes} B control; `;
    records.push({
      id: `${id} +leak`,
      bytesPerStep: c.bytesPerStep,
      control: c.bytesPerStep - r.bytesPerStep,
      note: prefix + c.note,
    });
  }

  if (!inject('perfUpdate') && baseline !== undefined) {
    const bound = baseline + allowance(baseline, inject('perfThreshold'));
    expect(r.bytesPerStep, `${id}: ${r.note}; baseline ${baseline}`).toBeLessThanOrEqual(bound);
  }
  if (c) expect(c.bytesPerStep - r.bytesPerStep, `${id} +leak: ${c.note}`).toBeGreaterThan(0.75 * controlBytes);
  return { r, c };
}
