/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

/**
 * The name among `names` nearest to `name`, at most a third of it changed (two letters from four on, one below, never
 * all of it; `most`: at most so many), else none: what a message about an unknown name asks "did you mean".
 */
export function nearest(name: string, names: Iterable<string>, most = Number.POSITIVE_INFINITY): string | undefined {
  let best: string | undefined;
  let least = Math.min(name.length, most + 1, (name.length < 4 ? 1 : Math.max(2, Math.floor(name.length / 3))) + 1);
  for (const n of names) {
    // (as many letters more or fewer are as many changes: a long text is compared with nothing)
    if (Math.abs(n.length - name.length) >= least) continue;
    const d = distance(name, n);
    if (d < least) [best, least] = [n, d];
  }
  return best;
}

/** The edit distance of two short words: letters changed, added, removed or swapped with their neighbour. */
function distance(a: string, b: string): number {
  let before: number[] = [];
  let row = Array.from({ length: b.length + 1 }, (_, i) => i);
  for (let i = 1; i <= a.length; i++) {
    const next = [i];
    for (let j = 1; j <= b.length; j++) {
      const d = Math.min(row[j] + 1, next[j - 1] + 1, row[j - 1] + (a[i - 1] === b[j - 1] ? 0 : 1));
      const swapped = i > 1 && j > 1 && a[i - 1] === b[j - 2] && a[i - 2] === b[j - 1];
      next.push(swapped ? Math.min(d, before[j - 2] + 1) : d);
    }
    before = row;
    row = next;
  }
  return row[b.length];
}
