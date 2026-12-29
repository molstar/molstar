/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { ComputeContext, StorageBuffer } from '../compute.js';
import type { Texture } from '../texture.js';

/** How long a scratch buffer is kept after its last use (buffers released alike: the blob clustering's) */
export const ScratchIdleMs = 3000;
const IdleMs = ScratchIdleMs;

type Use = { timer: ReturnType<typeof setTimeout> | undefined; lastUse: number };
type Scratch = Use & { buffer: StorageBuffer };

const scratches = new WeakMap<ComputeContext, Map<string, Scratch>>();
/** the textures used as scratch (`noteScratchTexture`), by context, till let go */
const textures = new WeakMap<ComputeContext, Map<Texture, Use>>();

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
  if (scratch.timer === undefined) {
    armRelease(scratch, () => {
      if (perContext.get(key) !== scratch) return;
      // destroying waits for the submission of commands recorded with it
      perContext.delete(key);
      scratch.buffer.destroy();
    });
  }
  return scratch.buffer;
}

/** Releases the scratch buffer of `key` now, not once idle: one of a user that is gone. As `releaseScratchBuffers` */
export function releaseScratchBuffer(compute: ComputeContext, key: string) {
  const perContext = scratches.get(compute);
  const scratch = perContext?.get(key);
  if (!scratch) return;
  clearTimeout(scratch.timer);
  scratch.buffer.destroy();
  perContext!.delete(key);
}

/**
 * A use of `texture` noted, one its owner keeps between computations that each write what they read of it in commands
 * recorded without awaiting in between (the density of the surfaces made one at a time): its storage let go once unused
 * as long as a scratch buffer is kept, allocated again by its next `define`. Why: grown to the largest grid it ever
 * took it held that for good, near a GB after one large molecule's fine surface
 */
export function noteScratchTexture(compute: ComputeContext, texture: Texture) {
  let perContext = textures.get(compute);
  if (!perContext) textures.set(compute, (perContext = new Map()));
  let use = perContext.get(texture);
  if (!use) perContext.set(texture, (use = { timer: undefined, lastUse: 0 }));
  use.lastUse = performance.now();
  if (use.timer === undefined) {
    armRelease(use, () => {
      perContext.delete(texture);
      // released once the commands recorded with it are submitted
      texture.define(1, 1, 1);
    });
  }
}

/**
 * Releases the scratch buffers of `compute` now, and what its scratch textures hold, not once idle for a few seconds:
 * what a benchmark does between builds, so that the next pays for its buffers as a first one does. Destroying waits for
 * the submission of commands recorded with them; a later call creates its buffer again
 */
export function releaseScratchBuffers(compute: ComputeContext) {
  const perContext = scratches.get(compute);
  for (const scratch of perContext?.values() ?? []) {
    clearTimeout(scratch.timer);
    scratch.buffer.destroy();
  }
  perContext?.clear();
  const used = textures.get(compute);
  for (const [texture, use] of used ?? []) {
    clearTimeout(use.timer);
    texture.define(1, 1, 1);
  }
  used?.clear();
}

/** `release` called `delay` ms from now unless used meanwhile: then armed again for the rest of its idle time */
function armRelease(use: Use, release: () => void, delay = IdleMs) {
  use.timer = setTimeout(() => {
    use.timer = undefined;
    const idle = performance.now() - use.lastUse;
    if (idle < IdleMs) armRelease(use, release, IdleMs - idle);
    else release();
  }, delay);
  // not keeping Node (headless rendering, tests) alive: its timers are objects, browsers' numbers
  if (typeof use.timer === 'object') use.timer.unref();
}
