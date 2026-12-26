/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

/**
 * `work`'s end, or the stop as soon as it comes (work shared with others goes on). Past it nothing was stopped: what
 * follows may write.
 */
export async function untilStopped<T>(work: Promise<T> | undefined, signal: AbortSignal | undefined) {
  let off: (() => void) | undefined;
  const stopped = new Promise<never>((_, reject) => {
    if (!signal) return;
    const stop = () => reject(signal.reason);
    if (signal.aborted) return stop();
    signal.addEventListener('abort', stop, { once: true });
    off = () => signal.removeEventListener('abort', stop);
  });
  try {
    return await Promise.race([stopped, work]);
  } finally {
    off?.();
  }
}
