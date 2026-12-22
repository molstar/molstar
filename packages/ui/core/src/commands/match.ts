/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The UI's text matching: fuzzy matching (commands §4.3: command titles, aliases, presets and a field's choices), and a
// search's words (styles §8: a form's search, Help's over keys). No imports: every layer reads it.

/** How well a word of the query fits the text: a whole word of it, a word's start, letters together, scattered ones. */
const Whole = 3;
const Start = 2;
const Together = 1;
const Scattered = 0;
/** A tier's worth: more than the letters of any query score. */
const Tier = 1000;

const Letter = /[\p{L}\p{N}]/u;
/** Whether a word may start or end between `t[i - 1]` and `t[i]`. */
const edge = (t: string, i: number) => i <= 0 || i >= t.length || !Letter.test(t[i - 1]) || !Letter.test(t[i]);

/**
 * The first place at or after `from` where `word` fits `t` at least as well as `tier`; -1 none. One letter is whole at
 * any word's start: typed first, it is the start of a word, not the article "a".
 */
function placeOf(t: string, word: string, from: number, tier: number): number {
  for (let i = t.indexOf(word, from); i >= 0; i = t.indexOf(word, i + 1)) {
    if (tier === Together || (edge(t, i) && (tier === Start || word.length === 1 || edge(t, i + word.length))))
      return i;
  }
  return -1;
}

/** Every word's letters, each word at its first place after the one before, all of `tier` or better; none if one has none. */
function placeAll(t: string, words: readonly string[], tier: number): number[] | undefined {
  const at: number[] = [];
  let from = 0;
  for (const word of words) {
    const i = placeOf(t, word, from, tier);
    if (i < 0) return undefined;
    // the space between two words side by side is the match's too
    if (at.length && i === from + 1 && t[from] === ' ') at.push(from);
    for (let k = 0; k < word.length; k++) at.push(i + k);
    from = i + word.length;
  }
  return at;
}

/**
 * Where the query's letters are in the text, in order, and how well they fit (the tier of its worst word): each word
 * whole where every one is, else each at a word's start, else each together, else the letters one by one (the first
 * that fit). None where they are not all there in order.
 */
function matchOf(text: string, query: string): { at: number[]; tier: number } | undefined {
  const t = text.toLowerCase();
  const q = query.toLowerCase().trim();
  const at: number[] = [];
  for (let i = 0; i < t.length && at.length < q.length; i++) if (t[i] === q[at.length]) at.push(i);
  if (at.length < q.length) return undefined;
  if (!q) return { at, tier: Scattered };
  const words = q.split(/\s+/);
  for (let tier = Whole; tier > Scattered; tier--) {
    const placed = placeAll(t, words, tier);
    if (placed) return { at: placed, tier };
  }
  return { at, tier: Scattered };
}

/**
 * Subsequence match, case-insensitive: letters in order, more the better the query's words fit the text (`matchOf`'s
 * tiers: a whole word before a word's start, before letters together, before scattered ones, whatever their letters
 * score); within a tier start, word-start and contiguous hits score more, a shorter text a little.
 */
export function fuzzyScore(text: string, query: string): number | undefined {
  const m = matchOf(text, query);
  if (!m) return undefined;
  if (!m.at.length) return 0;
  let score = m.tier * Tier;
  let last = -2;
  for (const i of m.at) {
    score += i === last + 1 ? 3 : 1;
    if (i === 0) score += 4;
    else if (/[\s._:-]/.test(text[i - 1])) score += 2;
    last = i;
  }
  return score - text.length * 0.01;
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

/** Where `fuzzyScore` found the query's letters in the text, for highlighting; empty if none. */
export function matchPositions(text: string, query: string): number[] {
  return matchOf(text, query)?.at ?? [];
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
