/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A longest common subsequence of two key sequences (_spec/patches.md "Patches", `diff(a, b)`): Myers' O((n+m)·D) walk,
// keys of duplicable children having no O(n log n) form. Greedy along each diagonal, so among equal choices a match
// lands on the earliest item of `a`: the output is deterministic. Bounded: past `bound` steps (each diagonal visited
// and each step along one) it gives up, and the caller falls back.

/**
 * The matched pairs of a longest common subsequence of `a` and `b`, in order (`a` indices, `b` indices), or undefined
 * past `bound` steps of the walk.
 */
export function commonRun(
  a: readonly string[],
  b: readonly string[],
  bound: number,
): { readonly a: number[]; readonly b: number[] } | undefined {
  const n = a.length;
  const m = b.length;
  // the common prefix and suffix: a diagonal each, walked once
  let lo = 0;
  while (lo < n && lo < m && a[lo] === b[lo]) lo++;
  let hi = 0;
  while (hi < n - lo && hi < m - lo && a[n - 1 - hi] === b[m - 1 - hi]) hi++;
  let steps = lo + hi;
  const outA: number[] = [];
  const outB: number[] = [];
  for (let i = 0; i < lo; i++) outA.push(i), outB.push(i);
  const N = n - lo - hi;
  const M = m - lo - hi;
  if (N > 0 && M > 0) {
    const max = N + M;
    const v = new Int32Array(2 * max + 3);
    const off = max + 1;
    /** After each `d`, the furthest x on diagonals -d..d. */
    const trace: Int32Array[] = [];
    let end = -1;
    for (let d = 0; d <= max && end < 0; d++) {
      for (let k = -d; k <= d; k += 2) {
        let x = k === -d || (k !== d && v[off + k - 1] < v[off + k + 1]) ? v[off + k + 1] : v[off + k - 1] + 1;
        let y = x - k;
        steps++;
        while (x < N && y < M && a[lo + x] === b[lo + y]) x++, y++, steps++;
        v[off + k] = x;
        if (steps > bound) return undefined;
        if (x >= N && y >= M) {
          end = d;
          break;
        }
      }
      trace.push(v.slice(off - d, off + d + 1));
    }
    // back from the end, each diagonal's snake read as matches
    const pairs: [number, number][] = [];
    let x = N;
    let y = M;
    for (let d = end; d > 0; d--) {
      const prev = trace[d - 1];
      const at = (k: number) => prev[k + d - 1];
      const k = x - y;
      const pk = k === -d || (k !== d && at(k - 1) < at(k + 1)) ? k + 1 : k - 1;
      const px = at(pk);
      const py = px - pk;
      // the edit from the previous point (down: an item of b; right: one of a), then this diagonal's snake
      const [mx, my] = pk === k + 1 ? [px, py + 1] : [px + 1, py];
      while (x > mx && y > my) {
        pairs.push([x - 1, y - 1]);
        x--, y--;
      }
      x = px;
      y = py;
    }
    while (x > 0 && y > 0) {
      pairs.push([x - 1, y - 1]);
      x--, y--;
    }
    for (let i = pairs.length - 1; i >= 0; i--) outA.push(lo + pairs[i][0]), outB.push(lo + pairs[i][1]);
  }
  for (let i = hi; i > 0; i--) outA.push(n - i), outB.push(m - i);
  return { a: outA, b: outB };
}
