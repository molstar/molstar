/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Find in the command menu (commands §5.6): the sources the app registers, what a search answers, the menu's words.

import type { IconName } from '../../components/icon/icon.js';

/** Rows a group shows before its Show all row (commands §5.6). */
export const FindMostRows = 8;

/** One answer of a search: a thing the app can pick (select it, fly to it) or open the menu of. */
export interface FindAnswer {
  /** Unique within its group. */
  readonly id: string;
  readonly label: string;
  /** What it says more (where it is, what it is), muted after the label. */
  readonly detail?: string;
  readonly icon?: IconName;
}

/** A source's answers under one caption: the source's title, or the group's own when a source returns several. */
export interface FindGroup<A extends FindAnswer = FindAnswer> {
  /** Unique within its source; none for a source's only group. */
  readonly id?: string;
  /** The caption; the source's title by default. */
  readonly title?: string;
  readonly answers: readonly A[];
  /** How many there are when `answers` is only the first of them; its length by default. */
  readonly count?: number;
}

/** What a search answers: one group, or several (a caption each). */
export type FindResult<A extends FindAnswer = FindAnswer> = FindGroup<A> | readonly FindGroup<A>[];

/**
 * A place the command menu finds things in (commands §5.6): its find mode opens by its `prefix` typed in the menu, or
 * opened for it (`CommandMenuProps.findMode`). The search is the app's; the menu debounces it on the frame and aborts
 * the one before through `signal`.
 */
export interface FindSource<A extends FindAnswer = FindAnswer> {
  readonly id: string;
  readonly title: string;
  /** Typed first in the menu (`/`, `@`): its find mode, this source alone. */
  readonly prefix?: string;
  /** Under the query box while the query is empty or fine (what to type, the query's language). */
  readonly hint?: string;
  /**
   * Its answers are listed with the commands too, under their matches, as they come (commands §5.6): what is typed in
   * the menu asks it, no prefix needed.
   */
  readonly listed?: boolean;
  /** The query's parse error, if it has one: shown under the box, no search run. */
  check?(query: string): string | undefined;
  /** The answers for a query (not empty, the prefix taken off); a rejection other than an abort is its error. */
  search(query: string, signal: AbortSignal): FindResult<A> | Promise<FindResult<A>>;
}

/** Find's words (`DefaultFindLabels`, English); parametrized ones are functions. */
export interface FindLabels {
  /** The query box's name. */
  find: string;
  /** The box's placeholder, every source. */
  placeholder: string;
  /** The box's placeholder, one source. */
  placeholderIn: (source: string) => string;
  /** Under the box with nothing typed and no source hint (with a query typed, the line is empty). */
  hint: string;
  /** Said while a search runs (the polite status). */
  searching: string;
  /** Said when a search answered. */
  found: (n: number) => string;
  /** Said when nothing was found, and shown where the answers would be. */
  nothing: string;
  /** The row past `FindMostRows` that shows every answer given: `n`, of `of` when there are more than those. */
  showAll: (n: number, of?: number) => string;
  /** A row's ⋯, by its label. */
  menuFor: (label: string) => string;
  /** The list's name. */
  answers: string;
  /** Find's code did not load. */
  notLoaded: string;
  /** The keys under the list. */
  move: string;
  pickKey: string;
  menuKey: string;
  clear: string;
}

export const DefaultFindLabels: FindLabels = {
  find: 'Find',
  placeholder: 'Find',
  placeholderIn: (source) => `Find in ${source}`,
  hint: 'Type to find.',
  searching: 'Searching…',
  found: (n) => (n === 1 ? '1 found' : `${n} found`),
  nothing: 'Nothing found.',
  showAll: (n, of) => (of === undefined ? `Show all ${n}` : `Show ${n} of ${of}`),
  menuFor: (label) => `Menu for ${label}`,
  answers: 'Answers',
  notLoaded: 'Find did not load: type again to try again.',
  move: 'move',
  pickKey: 'pick',
  menuKey: 'menu',
  clear: 'clear',
};

/** Find as registered with the command menu (`CommandMenuProps.find`): the sources and what a row does. */
export interface CommandMenuFind<A extends FindAnswer = FindAnswer> {
  readonly sources: readonly FindSource<A>[];
  /** A row picked (Enter, a click): the app selects it, flies to it; the menu closes. */
  pick(answer: A, source: FindSource<A>): void;
  /** A row's menu (its ⋯, a right-click, the menu key or Shift+F10), under `anchor`. None: rows have no menu. */
  menu?(answer: A, anchor: HTMLElement, source: FindSource<A>): void;
  labels?: Partial<FindLabels>;
}

/** The source a text's prefix names, if any (the longest prefix first: `@@` over `@`). */
export function findSourceOf<A extends FindAnswer>(
  sources: readonly FindSource<A>[],
  text: string,
): FindSource<A> | undefined {
  let best: FindSource<A> | undefined;
  for (const s of sources)
    if (s.prefix && text.startsWith(s.prefix) && (!best || s.prefix.length > (best.prefix?.length ?? 0))) best = s;
  return best;
}

/** The sources a find text asks and its query: a prefix's source alone, else `scope`'s, else every one. */
export function parseFind<A extends FindAnswer>(
  sources: readonly FindSource<A>[],
  text: string,
  scope?: string,
): { sources: readonly FindSource<A>[]; query: string } {
  const by = findSourceOf(sources, text);
  if (by) return { sources: [by], query: text.slice(by.prefix?.length ?? 0).trim() };
  const only = scope === undefined ? undefined : sources.find((s) => s.id === scope);
  return { sources: only ? [only] : sources, query: text.trim() };
}

/** What a find text asks: the sources, the query, its parse error, and the line under the box (commands §5.6). */
export interface FindAsk {
  readonly sources: readonly FindSource<any>[];
  readonly query: string;
  readonly error: string | undefined;
  readonly note: string;
}

export function askFind(find: CommandMenuFind<any>, labels: FindLabels, text: string, scope?: string): FindAsk {
  const { sources, query } = parseFind(find.sources, text, scope);
  let error: string | undefined;
  if (query) for (const s of sources) if ((error = s.check?.(query))) break;
  // a source's hint (its query's language) while the query is empty or fine; find's own only while it is empty
  const own = sources.length === 1 ? sources[0].hint : undefined;
  return { sources, query, error, note: error ?? own ?? (query ? '' : labels.hint) };
}

/**
 * Refuses (throws) a find source whose prefix collides with one of the menu's own prefixes (`prefixes`, `?` help): one
 * starts the other, so typed it would open one and hide the other (commands §5.6).
 */
export function checkFindPrefixes(sources: readonly FindSource<any>[], prefixes: readonly string[]): void {
  for (const s of sources) {
    if (!s.prefix) continue;
    const own = s.prefix;
    const hit = prefixes.find((p) => p.startsWith(own) || own.startsWith(p));
    if (hit !== undefined)
      throw new Error(
        `Find source "${s.id}": its prefix "${own}" collides with the command menu's prefix "${hit}" (one starts the other); give it another prefix.`,
      );
  }
}
