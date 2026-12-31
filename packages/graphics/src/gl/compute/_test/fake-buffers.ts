/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { ComputeContext, StorageBuffer } from '../../compute.js';
import { createPendingWork } from '../../pending-work.js';

/** Storage buffers of words without a device, their reads landing as `land` says, and what they are asked for */
export function createFakeBuffers() {
  const pending = createPendingWork();
  const reads: (() => void)[] = [];
  let copies = 0;
  const createBuffer = (byteLength: number): StorageBuffer & { words: Uint32Array } => {
    const words = new Uint32Array(byteLength / 4);
    let isDestroyed = false;
    return {
      words,
      byteLength,
      copyTo(target: { words: Uint32Array }, from = 0, to = 0, length = byteLength) {
        if (isDestroyed) throw new Error('copied after its destroy');
        copies += 1;
        target.words.set(words.subarray(from / 4, (from + length) / 4), to / 4);
      },
      readAsync(from = 0, length = byteLength, quiet?: boolean) {
        if (isDestroyed) throw new Error('read after its destroy');
        const data = words.slice(from / 4, (from + length) / 4).buffer;
        const read = new Promise<ArrayBuffer>((resolve) => reads.push(() => resolve(data)));
        return pending.track(read, 'read', { quiet });
      },
      get isDestroyed() {
        return isDestroyed;
      },
      destroy: () => void (isDestroyed = true),
    } as unknown as StorageBuffer & { words: Uint32Array };
  };
  return {
    pending,
    compute: { createBuffer } as unknown as ComputeContext,
    createBuffer,
    /** the reads under way */
    reads,
    get copies() {
      return copies;
    },
    /** the reads under way landed, what takes them run */
    async land() {
      for (const read of reads.splice(0)) read();
      for (let i = 0; i < 8; ++i) await Promise.resolve();
    },
  };
}
