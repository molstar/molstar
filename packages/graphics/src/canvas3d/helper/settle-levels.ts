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
 * has its cull another each time). `onWait` called before each wait. With `getMadeCount` (another number once more is
 * made, `Scene.getViewMadeCount`) `maxMs` is the time without anything made, the primes as many as at most
 */
export async function settleLevels(
  prime: () => Promise<{ made: Promise<boolean> | undefined }>,
  maxMs: number,
  onWait?: () => Promise<void> | void,
  getMadeCount?: () => number,
): Promise<boolean> {
  let until = performance.now() + maxMs;
  let count = getMadeCount?.();
  /** whether time is left: more of it where some were made since last asked */
  const hasTime = () => {
    if (performance.now() < until) return true;
    const now = getMadeCount?.();
    if (now === count) return false;
    count = now;
    until = performance.now() + maxMs;
    return true;
  };
  for (let i = 0; i < MaxPrimes; ++i) {
    const { made } = await prime();
    if (!made) return true;
    if (!hasTime()) return false;
    await onWait?.();
    let result: boolean | 'late';
    do {
      let timer: ReturnType<typeof setTimeout> | undefined;
      const timeout = new Promise<'late'>((resolve) => {
        timer = setTimeout(() => resolve('late'), Math.max(until - performance.now(), 0));
      });
      try {
        result = await Promise.race([made, timeout]);
      } finally {
        clearTimeout(timer);
      }
      if (result === 'late' && !hasTime()) return false;
    } while (result === 'late');
    if (!result) return true;
  }
  return false;
}
