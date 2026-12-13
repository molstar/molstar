/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A case of the quick allocation tier (_spec §3; `perfTests` in `vitest.mjs`): its bytes a step, read against the package's
// baseline, and a positive control (the same step plus a known leak) that the measurement must see. The control's leak
// is `leak`'s 88 bytes for a step that allocates little and steadily; a step of kilobytes, or one whose windows
// disagree by more than a few bytes, gets a leak scaled to it, or the leak would hide in its noise. The guard's canary,
// in a package's tier: `@molstar/ui`'s `src/testing/_test/alloc-canary.quick.ts` (_spec §3).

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

// `leak` optimized once a process, before a control first runs it
for (let k = 0; k < 20_000; k++) leak(k);

/** The control of a case: its step plus a leak of `bytes` a step, measured from a cold start (_spec §3). */
function measureControl(step: (i: number) => void, bytes: number, steps: number): Alloc {
  const withLeak = bytes === LEAK_BYTES ? leaking(step) : leakingBytes(step, bytes);
  const warm = Math.max(steps, 40);
  return measureBytesPerStep(withLeak, { warmSteps: warm, steps, windows: 3, maxWarmSteps: warm });
}

/** The case's bytes a step within its baseline's allowance; a case without a baseline is new and passes. */
function holdToBaseline(id: string, r: Alloc, baseline: number | undefined) {
  if (baseline === undefined || inject('perfUpdate')) return;
  const most = baseline + allowance(baseline, inject('perfThreshold'));
  expect(
    r.bytesPerStep,
    `${id} allocates more than its baseline of ${baseline} B a step allows (${r.note})`,
  ).toBeLessThanOrEqual(most);
}

/**
 * Measures `step` as the case `id`: its bytes a step, held to the package's baseline unless updating, and its control,
 * which must read at least three quarters of its leak above the case. The records go on the task first, so a failing
 * case still shows in the report.
 */
export function quickCase(
  task: QuickTask,
  id: string,
  step: (i: number) => void,
  options: QuickOptions = {},
): { r: Alloc; c?: Alloc } {
  const r = measureBytesPerStep(step, options);
  const baseline = inject('perfBaseline')[id];
  const records = (task.meta.alloc ??= []);
  records.push({ id, bytesPerStep: r.bytesPerStep, baseline, note: r.note });
  if (options.control === false) {
    holdToBaseline(id, r, baseline);
    return { r };
  }

  const leakBytes = scaledBytes(r);
  const c = measureControl(step, leakBytes, options.steps ?? 1_000);
  const seen = c.bytesPerStep - r.bytesPerStep;
  const scaledNote = leakBytes === LEAK_BYTES ? '' : `scaled leak ${leakBytes} B; `;
  records.push({ id: `${id} +leak`, bytesPerStep: c.bytesPerStep, control: seen, note: scaledNote + c.note });

  holdToBaseline(id, r, baseline);
  expect(seen, `${id}: the control's leak of ${leakBytes} B a step was not seen (${c.note})`).toBeGreaterThan(
    0.75 * leakBytes,
  );
  return { r, c };
}
