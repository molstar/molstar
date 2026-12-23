/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

/** Primes of a view for the levels of detail it wants, at most (`settleLevels`) */
const MaxPrimes = 8;

/**
 * A view primed (`prime`: told what it wants of the finer levels of detail, nothing drawn) and what it wants made
 * waited for, again till nothing is left to make, within `maxMs` and `MaxPrimes` primes: whether it is
 * (`levels-of-detail.md §5`). `prime` gives what to wait for (`Scene.whenViewMade`), none: settled; so where it comes
 * to that nothing was left to make (false), a view's records read back to tell (each prime's: a scene drawn meanwhile
 * has its cull another each time). `onWait` called before each wait
 */
export async function settleLevels(
  prime: () => Promise<{ made: Promise<boolean> | undefined }>,
  maxMs: number,
  onWait?: () => Promise<void> | void,
): Promise<boolean> {
  const until = performance.now() + maxMs;
  for (let i = 0; i < MaxPrimes; ++i) {
    const { made } = await prime();
    if (!made) return true;
    const left = until - performance.now();
    if (left <= 0) return false;
    await onWait?.();
    let timer: ReturnType<typeof setTimeout> | undefined;
    const timeout = new Promise<'late'>((resolve) => {
      timer = setTimeout(() => resolve('late'), left);
    });
    try {
      const result = await Promise.race([made, timeout]);
      if (result === 'late') return false;
      if (!result) return true;
    } finally {
      clearTimeout(timer);
    }
  }
  return false;
}
