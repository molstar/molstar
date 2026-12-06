/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { ComputeContext, StorageBuffer } from '../compute.js';

/** How long a scratch buffer is kept after its last use (buffers released alike: the blob clustering's) */
export const ScratchIdleMs = 3000;
const IdleMs = ScratchIdleMs;

type Scratch = { buffer: StorageBuffer; timer: ReturnType<typeof setTimeout> | undefined; lastUse: number };

const scratches = new WeakMap<ComputeContext, Map<string, Scratch>>();

/**
 * A storage buffer of at least `byteLength` bytes for the intermediate results of one computation, kept per context and
 * `key` between calls and grown when too small, released when unused for a few seconds. Creating large buffers costs
 * more than the computations using them (WebGPU: resource creation in the GPU process). Its contents are left over from
 * the last use: clear what the computation reads before writing. Use it only in commands recorded without awaiting in
between: another computation may get the same buffer meanwhile.
 */
export function getScratchBuffer(compute: ComputeContext, key: string, byteLength: number): StorageBuffer {
  let perContext = scratches.get(compute);
  if (!perContext) {
    perContext = new Map();
    scratches.set(compute, perContext);
  }
  let scratch = perContext.get(key);
  if (!scratch || scratch.buffer.byteLength < byteLength) {
    if (scratch) {
      clearTimeout(scratch.timer);
      scratch.buffer.destroy();
    }
    scratch = { buffer: compute.createBuffer(byteLength, key), timer: undefined, lastUse: 0 };
    perContext.set(key, scratch);
  }
  // the use noted, the timer armed once: not reset per call (thousands a frame, many units' fields)
  scratch.lastUse = performance.now();
  if (scratch.timer === undefined) armRelease(perContext, key, scratch, IdleMs);
  return scratch.buffer;
}

/**
 * Releases the scratch buffers of `compute` now, not once idle for a few seconds: what a benchmark does between builds,
 * so that the next pays for its buffers as a first one does. Destroying waits for the submission of commands recorded
 * with them; a later call creates its buffer again
 */
export function releaseScratchBuffers(compute: ComputeContext) {
  const perContext = scratches.get(compute);
  if (!perContext) return;
  for (const scratch of perContext.values()) {
    clearTimeout(scratch.timer);
    scratch.buffer.destroy();
  }
  perContext.clear();
}

/** Released `delay` ms from now unless used meanwhile: then armed again for the rest of its idle time */
function armRelease(perContext: Map<string, Scratch>, key: string, scratch: Scratch, delay: number) {
  scratch.timer = setTimeout(() => {
    scratch.timer = undefined;
    if (perContext.get(key) !== scratch) return;
    const idle = performance.now() - scratch.lastUse;
    if (idle < IdleMs) {
      armRelease(perContext, key, scratch, IdleMs - idle);
      return;
    }
    // destroying waits for the submission of commands recorded with it
    perContext.delete(key);
    scratch.buffer.destroy();
  }, delay);
  // not keeping Node (headless rendering, tests) alive: its timers are objects, browsers' numbers
  if (typeof scratch.timer === 'object') scratch.timer.unref();
}
