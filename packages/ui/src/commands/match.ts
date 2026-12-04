/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The UI's text matching: fuzzy matching (commands §4.3: command titles, aliases, presets and a field's choices), and a
// search's words (styles §8: a form's search, Help's over keys). No imports: every layer reads it.

/** Subsequence match, case-insensitive: letters in order; start, word-start and contiguous hits score more. */
export function fuzzyScore(text: string, query: string): number | undefined {
  const t = text.toLowerCase();
  const q = query.toLowerCase().trim();
  if (!q) return 0;
  let score = 0;
  let j = 0;
  let last = -2;
  for (let i = 0; i < t.length && j < q.length; i++) {
    if (t[i] !== q[j]) continue;
    score += i === last + 1 ? 3 : 1;
    if (i === 0) score += 4;
    else if (/[\s._:-]/.test(t[i - 1] as string)) score += 2;
    last = i;
    j++;
  }
  return j === q.length ? score - t.length * 0.01 : undefined;
}

/** Items that match a query, best first; all of them, in order, for an empty query. */
export function rankBy<T>(items: readonly T[], query: string, text: (item: T) => string): T[] {
  if (!query.trim()) return [...items];
  return items
    .map((item) => ({ item, s: fuzzyScore(text(item), query) }))
    .filter((x): x is { item: T; s: number } => x.s !== undefined)
    .sort((a, b) => b.s - a.s)
    .map((x) => x.item);
}

/** Where `fuzzyScore` found the query's letters in the text (the same greedy pass), for highlighting; empty if none. */
export function matchPositions(text: string, query: string): number[] {
  const t = text.toLowerCase();
  const q = query.toLowerCase().trim();
  const at: number[] = [];
  let j = 0;
  for (let i = 0; i < t.length && j < q.length; i++) {
    if (t[i] !== q[j]) continue;
    at.push(i);
    j++;
  }
  return j === q.length ? at : [];
}

/**
 * The words of a (normalized) search a level does not match: a search's words may each match at any level of a row's
 * path (a settings group, a nested group, the row's own label or description), so "perf qua" finds Performance ›
 * Quality. Each level takes the words its text contains and passes the rest down; nothing left: the level shows whole.
 */
export function searchRest(text: string, q: string): string {
  if (!q) return q;
  const t = text.toLowerCase();
  if (!q.includes(' ')) return t.includes(q) ? '' : q;
  return q
    .split(' ')
    .filter((w) => w && !t.includes(w))
    .join(' ');
}

/**
 * Whether a search takes a text: every word of the search (trimmed, any case, any order) is in it, as a form's search
 * reads a row (`searchRest`); blank takes every text. Help's search over keys and its Basics reads the same way.
 */
export function searchTakes(text: string, query: string): boolean {
  const q = query.trim().toLowerCase().replace(/\s+/g, ' ');
  return !q || !searchRest(text, q);
}
