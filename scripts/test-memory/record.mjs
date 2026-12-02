/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The memory recorder of `scripts/test-memory/run.mjs`: a setup file the root `vitest.config.ts` puts first in every
// project when `MOLSTAR_MEMORY_LOG` names a file. Each test file appends one line to it: its worker's pid, the file, and
// the worker's memory when the file starts and when it ends (after `vitest.setup.ts`'s cleanup: hooks run as a stack, so
// this file's `afterAll` runs last). `MOLSTAR_MEMORY_GC=1` collects before each reading: the heap then is what the
// worker keeps, not what it has not yet collected (the leak's measure; slower, and the RSS reads lower than a run's).
// `MOLSTAR_MEMORY_CONFIRM=<MB>` (the guard's bound) collects only when a file's end reads over it, and records what is
// left: a run pays for no collection unless a worker comes near the bound, and garbage alone never fails the guard.

import { appendFileSync } from 'node:fs';
import { getHeapStatistics, setFlagsFromString } from 'node:v8';
import { runInNewContext } from 'node:vm';
import { afterAll, beforeAll } from 'vitest';

const log = process.env.MOLSTAR_MEMORY_LOG;
const confirm = Number(process.env.MOLSTAR_MEMORY_CONFIRM) || undefined;
const collect = !!process.env.MOLSTAR_MEMORY_GC;
let gc;
if (collect || confirm) {
  setFlagsFromString('--expose-gc');
  gc = runInNewContext('gc');
}

const MB = 1024 * 1024;
function read(collected = collect) {
  if (collected) gc();
  const m = process.memoryUsage();
  return {
    t: Date.now(),
    rss: Math.round(m.rss / MB),
    heap: Math.round(m.heapUsed / MB),
    // typed arrays' and buffers' stores, outside the heap
    external: Math.round(m.external / MB),
    // the worker's peak so far (kilobytes)
    peak: Math.round(process.resourceUsage().maxRSS / 1024),
    // the worker's heap limit (`--max-old-space-size`, or V8's own)
    limit: Math.round(getHeapStatistics().heap_size_limit / MB),
  };
}

let start;
let file;
// Vitest 5 passes the file's suite second (the first is the fixtures' context, which must be destructured)
beforeAll(({}, suite) => {
  file = suite?.file?.filepath ?? suite?.filepath;
  start = read();
});
afterAll(() => {
  if (!log || !start) return;
  let end = read();
  if (confirm && end.heap > confirm) end = { ...read(true), confirmed: true };
  appendFileSync(log, `${JSON.stringify({ pid: process.pid, file, start, end })}\n`);
});
