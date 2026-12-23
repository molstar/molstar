/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The UI's text matching: fuzzy matching (text §1: command titles, aliases, presets and a field's choices), and a
// search's words (styles §8: a form's search, Help's over keys). No imports: every layer reads it.

/** How well a word of the query fits the text: a whole word of it, a word's start, letters together, scattered ones. */
const Whole = 3;
const Start = 2;
const Together = 1;
const Scattered = 0;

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

/** How well a text fits a query: compared by `compareFits`, never added up. */
export interface TextFit {
  /** How well its words fit: 3 whole, 2 at a word's start, 1 their letters together, 0 scattered (the worst word's). */
  readonly tier: number;
  /** Where the letters are: more at the start, at a word's start, side by side. Within a tier only. */
  readonly score: number;
}

/** As it is compared whole: no case, no "…" of a command that asks, one space between words. */
const fold = (s: string) => s.trim().replace(/…$/, '').replace(/\s+/g, ' ').toLowerCase();

/** Whether the query is the text itself, whatever its case and ending ("Load…"): first in any list. */
export function isExact(text: string, query: string): boolean {
  return fold(text) === fold(query);
}

/** How well the text fits the query, case-insensitive; none where the query's letters are not in it, in order. */
export function fitOf(text: string, query: string): TextFit | undefined {
  const m = matchOf(text, query);
  if (!m) return undefined;
  let score = 0;
  let last = -2;
  for (const i of m.at) {
    score += i === last + 1 ? 3 : 1;
    if (i === 0) score += 4;
    else if (/[\s._:-]/.test(text[i - 1])) score += 2;
    last = i;
  }
  return { tier: m.tier, score };
}

/** The better fit first, by its tier, then its score within it; 0 for two that fit alike. */
export function compareFits(a: TextFit, b: TextFit): number {
  return b.tier - a.tier || b.score - a.score;
}

/**
 * What a search shows of what it found: letters scattered over a text ("cartoon" in "Clear the connection") only when
 * nothing fits better, as a last guess at what was meant.
 */
export function withoutScattered<T extends { readonly fit: TextFit }>(found: readonly T[]): readonly T[] {
  return found.some((x) => x.fit.tier > 0) ? found.filter((x) => x.fit.tier > 0) : found;
}

/** Items that match a query, best first; all of them, in order, for an empty query. */
export function rankBy<T>(items: readonly T[], query: string, text: (item: T) => string): T[] {
  if (!query.trim()) return [...items];
  const found = items.flatMap((item) => {
    const t = text(item);
    const fit = fitOf(t, query);
    return fit ? [{ item, fit, exact: isExact(t, query) }] : [];
  });
  return [...withoutScattered(found)]
    .sort((a, b) => Number(b.exact) - Number(a.exact) || compareFits(a.fit, b.fit))
    .map((x) => x.item);
}

/** Where `fitOf` found the query's letters in the text, for highlighting; empty if none. */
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
