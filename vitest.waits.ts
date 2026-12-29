/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { vi } from 'vitest';
import { WaitBudgetMs } from './test-harness/src/wait.js';

// `vi.waitFor` and `vi.waitUntil` wait as long as the harness's `until` where a test gives no time (`test-harness`
// `_spec` §8), not Vitest's second: a viewer's first rows take longer on a busy machine (CI), and a wait that holds ends
// at once either way. Vitest has no option for it. Once a worker: its files share `vi`.
const Patched = Symbol.for('molstar.test.waits');
type Options = number | { timeout?: number; interval?: number } | undefined;
const withBudget = (options: Options) =>
  typeof options === 'number' ? options : { ...options, timeout: options?.timeout ?? WaitBudgetMs };
const own = vi as typeof vi & { [Patched]?: true };
if (!own[Patched]) {
  own[Patched] = true;
  const { waitFor, waitUntil } = vi;
  vi.waitFor = ((f: () => unknown, options?: Options) => waitFor(f, withBudget(options))) as typeof vi.waitFor;
  vi.waitUntil = ((f: () => unknown, options?: Options) => waitUntil(f, withBudget(options))) as typeof vi.waitUntil;
}
