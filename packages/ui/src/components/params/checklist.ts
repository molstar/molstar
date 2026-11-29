/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A multi-select's words and search, with no DOM (params §3): what its closed field says, and which options a search
// keeps. The view is `MultiSelectRow` (extra-controls.tsx).

/** Past this many options the opened checklist has a search (params §3: a few are seen at once). */
export const ChecklistSearchPast = 5;

/**
 * What a closed multi-select says (params §3): nothing chosen, `none` (the param's `emptyValue`, else the form's
 * None); every one of two or more, `all` (the form's `everyChosen`: a host's "All representations"); one or two, their
 * names ("Cartoon, Ball & Stick"); more, the count ("3 of 7"). Values outside the options (`other`: a type not listed)
 * are counted after ("Cartoon + 1 other"), and every option is then not all. Why a count past two: names past two
 * are cut off in a field a column wide.
 */
export function checklistSummary(
  chosen: readonly string[],
  total: number,
  words: { readonly none: string; readonly all: string; readonly some: (count: number, total: number) => string },
  other = 0,
  others: (count: number) => string = (n) => `+ ${n}`,
): string {
  if (!chosen.length && !other) return words.none;
  const known =
    !other && total > 1 && chosen.length >= total
      ? words.all
      : chosen.length <= 2
        ? chosen.join(', ')
        : words.some(chosen.length, total);
  return other ? [known, others(other)].filter(Boolean).join(' ') : known;
}

/** Whether an option's label (its name: never its id) holds the search's text, case and the ends' spaces aside. */
export function checklistMatches(label: string, query: string): boolean {
  return label.toLowerCase().includes(query.trim().toLowerCase());
}
