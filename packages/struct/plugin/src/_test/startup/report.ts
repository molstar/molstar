/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

/** Prints a cold start's numbers: the process's time (module evaluation included), the creation's, the heap after GC. */
export function report(t0: number, dispose: () => void) {
  const processMs = performance.now();
  const gc = (globalThis as { gc?: () => void }).gc;
  gc?.();
  gc?.();
  const heapMB = process.memoryUsage().heapUsed / 2 ** 20;
  console.log(JSON.stringify({ processMs, createMs: processMs - t0, heapMB }));
  dispose();
  process.exit(0);
}
